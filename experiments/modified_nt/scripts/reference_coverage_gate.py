#!/usr/bin/env python3
"""Does the reference cover the molecule being predicted?

Having a deposited structure is not the same as having a deposited structure OF
WHAT IS PREDICTED. The input JSON is built from the entry's SEQRES, and some
depositors put a full-length sequence in SEQRES while modelling only part of it.
A masked cryo-EM reconstruction is the sharp case: the 30S head and body are
refined separately and deposited under their own codes, each containing one
domain of a 1,541-nt 16S whose SEQRES lists the whole molecule. Predicting the
whole subunit and scoring it against one domain is a different task from
predicting an RNA and scoring it against its own structure -- the chain mapping
fits a complete prediction onto a fragment, and the rest is simply unscored.

Measured per target, on the largest RNA chain:

    coverage      modelled residues / input-JSON sequence length
    max_gap       longest unmodelled run INSIDE the modelled span
    head / tail   unmodelled residues before the first and after the last,
                  measured in sequence positions, not author numbering, which
                  need not start at 1

A target passes if coverage is at least --min-coverage, or if everything missing
is short: no internal gap and no terminal truncation longer than --max-gap. The
second clause is what keeps an ordinary frayed terminus from being confused with
a missing domain -- 11ZJ loses 6 residues from one 3' end, 9H8G loses a
456-residue block from its middle, and a coverage fraction alone rates those
0.74 and 0.70.

    python reference_coverage_gate.py --targets 9S1D 9H8G ... --out gate.tsv
"""

import argparse
import csv
import json
import sys
from pathlib import Path

EXP = Path(__file__).resolve().parent.parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", default=str(EXP / "stage1_gates/refs_assembly1"))
    ap.add_argument("--inputs", default=str(EXP / "inputs"))
    ap.add_argument("--targets", nargs="+", required=True)
    ap.add_argument("--min-coverage", type=float, default=0.90)
    ap.add_argument("--max-gap", type=int, default=20)
    ap.add_argument("--out", default="")
    a = ap.parse_args()

    import gemmi

    rows = []
    print(f"{'target':7s} {'input':>6s} {'modelled':>8s} {'cov':>5s} {'head':>5s} "
          f"{'tail':>5s} {'maxgap':>7s}  verdict")
    for tgt in a.targets:
        tgt = tgt.upper()
        ij = Path(a.inputs) / tgt.lower() / "declared.json"
        src = Path(a.refs) / f"{tgt}.cif.gz"
        if not (ij.exists() and src.exists()):
            print(f"{tgt}: missing input JSON or reference", file=sys.stderr)
            return 1
        d = json.loads(ij.read_text())
        # Every RNA chain, each counted once per copy. Taking only the longest
        # chain hides the chains that carry the modifications: at 11ZJ the
        # longest RNA chain has no modified residue at all, and both sit on a
        # shorter one, so a gate on the longest chain never looks at the
        # molecule under study.
        lens = []
        for sq in d[0]["sequences"]:
            if "rnaSequence" not in sq:
                continue
            r = sq["rnaSequence"]
            lens.extend([len(r["sequence"])] * int(r.get("count", 1) or 1))
        if not lens:
            print(f"{tgt}: no RNA chain in the input", file=sys.stderr)
            continue
        n_input = sum(lens)

        stx = gemmi.read_structure(str(src))
        stx.setup_entities()
        ent = {e.name: e for e in stx.entities}
        pols = []
        for ch in stx[0]:
            pol = ch.get_polymer()
            if pol.check_polymer_type() != gemmi.PolymerType.Rna:
                continue
            # SEQRES length for this chain. Unmodelled residues carry no
            # label_seq in the coordinates, so the last modelled label_seq
            # understates the chain and would hide a truncated 3' end.
            n_seqres = 0
            sub = pol.subchain_id()
            for e in stx.entities:
                if sub in e.subchains and e.full_sequence:
                    n_seqres = len(e.full_sequence)
                    break
            pols.append((pol, n_seqres))
        if not pols:
            print(f"{tgt}: no RNA polymer in the reference", file=sys.stderr)
            continue

        # label_seq is the SEQRES position; author numbering need not start at 1
        # and for a domain deposition often does not (9SDQ's head is numbered in
        # the full-length 18S frame).
        # Gaps and truncations are per chain -- concatenating positions across
        # chains would read the step between two chains as one huge gap -- while
        # coverage is over all RNA in the entry.
        n_mod = 0
        head = tail = max_gap = 0
        per_chain = []
        for pol, n_seqres in pols:
            pos = sorted(r.label_seq for r in pol if r.label_seq is not None)
            if not pos:
                pos = sorted(r.seqid.num for r in pol)
            if not pos:
                continue
            n_mod += len(pos)
            # The chain's own SEQRES length, not the entry total.
            span = max(n_seqres, pos[-1], len(pos))
            gaps, prev = [], pos[0]
            for n in pos[1:]:
                if n > prev + 1:
                    gaps.append(n - prev - 1)
                prev = n
            g = max(gaps) if gaps else 0
            h = pos[0] - 1
            t = max(0, span - pos[-1])
            head = max(head, h)
            tail = max(tail, t)
            max_gap = max(max_gap, g)
            per_chain.append(f"{len(pos)}/{span}")
        cov = n_mod / n_input

        ok = cov >= a.min_coverage or (
            max_gap <= a.max_gap and head <= a.max_gap and tail <= a.max_gap)
        why = ""
        if not ok:
            why = (f"{max_gap}-residue internal gap" if max_gap > a.max_gap
                   else f"{head} missing at the 5' end" if head > a.max_gap
                   else f"{tail} missing at the 3' end")
        print(f"{tgt:7s} {n_input:6d} {n_mod:8d} {cov:5.2f} {head:5d} {tail:5d} "
              f"{max_gap:7d}  {'PASS' if ok else 'EXCLUDE: ' + why}")
        rows.append({"target": tgt, "input_len": n_input, "modelled": n_mod,
                     "chains": ";".join(per_chain),
                     "coverage": round(cov, 4), "head_missing": head,
                     "tail_missing": tail, "max_internal_gap": max_gap,
                     "passes": ok, "reason": why})

    if a.out and rows:
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        print(f"\nwritten: {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
