#!/usr/bin/env python3
"""Make a reference loadable by OST when a component has no one-letter code.

THE PROBLEM. Four scale-up references cannot be loaded by OST 2.11.1 at all --
not scored badly, refused, on their own, before any model is involved:

    9SDQ  RuntimeError: Sequence mismatch of residue "A.I2T49" with olc "?" and
          residue number "49". Character at that location in seqres: "X".
    9XTC / 9XTD / 9XTE   the same, for D2T in the ribosomal protein chain

I2T (a modified nucleotide) and D2T (a modified amino acid) ARE in OST's compound
library, but with no one-letter code: `FindCompound(code).one_letter_code == '?'`.
OST is then inconsistent with itself about them. Building the SEQRES it maps the
missing code to 'X' (verified: io.LoadMMCIF(seqres=True) returns 'ACXCA' around
position 49 of 9SDQ), while the residue-side sequence it derives from the
coordinates keeps '?'. ost/mol/alg/chain_mapping.py:2077 compares the two
characters literally and raises. Two spellings of "unknown", and the file is
rejected for the difference.

The comparison is only reached when EVERY polymer chain has SEQRES, which is why
9J5P survives the same '?'/'X' pair: one of its chains has none, so under -ft OST
falls back to sequence-identity chem grouping and never gets there.

WHAT DOES NOT WORK. Rewriting `_entity_poly.pdbx_seq_one_letter_code_can` to
agree with the compound library. Tried, and it is a no-op: OST derives the SEQRES
from `_entity_poly_seq` through the compound library and never reads that field.
No edit to the reference's sequence annotation can reconcile the two characters,
because the file is not where either character comes from.

Giving the compound library a one-letter code for these components would work and
is the wrong fix here: the library is the stereochemistry dictionary every other
target in this series was scored against, and replacing it would make the first
series incomparable.

WHAT THIS DOES. Drops `_entity_poly_seq`, so OST finds no SEQRES, warns, and
takes its own documented -ft fallback to sequence-identity chem grouping -- the
path 9J5P already takes. Coordinates, atoms, residue names and every other
category are untouched; only the derived-SEQRES source is removed.

That is a change of code path, so it is not assumed to be inert: --control scores
a real model against both the deposited and the stripped reference for a target
that loads BOTH ways, and requires the global lDDT and every per-residue value to
agree. Without that control this script would be trading a refused file for a
number produced by a different algorithm from the rest of the series.

    python ost_seqres_patch.py --out <dir> --targets 9SDQ 9XTC 9XTD 9XTE \\
        --control 9h8g --runs <runs dir>
"""

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))
EXP = Path(__file__).resolve().parent.parent


def strip_seqres(src, dst):
    """Copy a reference with `_entity_poly_seq` removed. Returns rows dropped."""
    import gemmi
    doc = gemmi.cif.read(str(src))
    blk = doc.sole_block()
    tab = blk.find_mmcif_category("_entity_poly_seq.")
    n = len(tab)
    if n:
        tab.erase()
    doc.write_file(str(dst))
    return n


def ost_lddt(model, ref, tools, work, tag):
    """(global lDDT, {residue key: value}) or (None, error) for a pair."""
    oj = Path(work) / f"{tag}.json"
    flags = list(tools.OST_BASE_FLAGS) + ["--local-lddt"]
    bad = tools.OST_FORBIDDEN.intersection(flags)
    if bad:
        raise RuntimeError(f"forbidden flags {bad}")
    p = subprocess.run(
        [tools.OST_BIN, "compare-structures", "-m", str(model), "-r", str(ref),
         "-o", str(oj)] + flags, capture_output=True, text=True, timeout=3600)
    if p.returncode != 0 or not oj.exists():
        last = (p.stderr or p.stdout).strip().splitlines()
        return None, (last[-1][:200] if last else "no output")
    d = json.loads(oj.read_text())
    if d.get("lddt") is None:
        return None, "no lddt in output"
    loc = d.get("local_lddt") or {}
    return float(d["lddt"]), {k: v for k, v in loc.items() if v is not None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", default=str(EXP / "stage1_gates/refs_assembly1"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--targets", nargs="+", required=True)
    ap.add_argument("--control", default="",
                    help="a target that loads BOTH ways (e.g. 9h8g). One of its "
                         "declared structures is scored against the deposited and "
                         "the stripped reference and the two must agree exactly.")
    ap.add_argument("--runs", default="", help="runs directory, for --control")
    a = ap.parse_args()

    from scoring import tools
    tools.assert_environment()

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    work = out / "_work"
    work.mkdir(parents=True, exist_ok=True)

    # The control first: if stripping SEQRES changes the numbers, nothing below
    # is worth writing.
    if a.control:
        tgt = a.control.lower()
        if not a.runs:
            print("--control needs --runs", file=sys.stderr)
            return 1
        cifs = sorted((Path(a.runs) / f"modnt_{tgt}_declared" / "latest").glob(
            "*/seed_*/predictions/*_sample_*.cif"))
        if not cifs:
            print(f"--control {tgt}: no declared structures under {a.runs}",
                  file=sys.stderr)
            return 1
        model = cifs[0]
        dep = Path(a.refs) / f"{tgt.upper()}.cif.gz"
        stripped = work / f"{tgt.upper()}.control_noseqres.cif"
        n = strip_seqres(dep, stripped)
        print(f"== control: {tgt.upper()}, {model.name}, "
              f"{n} _entity_poly_seq rows dropped ==")
        g1, l1 = ost_lddt(model, dep, tools, work, "ctrl_deposited")
        g2, l2 = ost_lddt(model, stripped, tools, work, "ctrl_stripped")
        if g1 is None or g2 is None:
            print(f"  control could not be scored: deposited {l1 if g1 is None else 'ok'}"
                  f", stripped {l2 if g2 is None else 'ok'}", file=sys.stderr)
            return 1
        shared = set(l1) & set(l2)
        worst = max((abs(l1[k] - l2[k]) for k in shared), default=0.0)
        print(f"  deposited SEQRES-based grouping: lDDT {g1:.6f}, "
              f"{len(l1)} residues")
        print(f"  stripped identity-based grouping: lDDT {g2:.6f}, "
              f"{len(l2)} residues")
        print(f"  residues in common {len(shared)}, "
              f"largest per-residue difference {worst:.6g}")
        if abs(g1 - g2) > 1e-6 or set(l1) != set(l2) or worst > 1e-6:
            print("  FAIL -- identity-based chem grouping does not reproduce the "
                  "SEQRES-based numbers on a target where both load, so the "
                  "stripped references would not be comparable with the rest of "
                  "the series", file=sys.stderr)
            return 1
        print("  identical: the fallback grouping changes no number on this target")

    report = []
    for tgt in a.targets:
        tgt = tgt.upper()
        src = Path(a.refs) / f"{tgt}.cif.gz"
        if not src.exists():
            print(f"{tgt}: no reference at {src}", file=sys.stderr)
            return 1
        dst = out / f"{tgt}.ostseqres.cif"
        n = strip_seqres(src, dst)
        before, b_detail = ost_lddt(src, src, tools, work, f"{tgt}_dep")
        after, a_detail = ost_lddt(dst, dst, tools, work, f"{tgt}_strip")
        ok = after is not None and abs(after - 1.0) <= 1e-6
        print(f"{tgt}: {n} _entity_poly_seq rows dropped -> {dst.name}")
        print(f"  deposited: {'loads' if before is not None else 'REFUSED'}"
              f"{'' if before is not None else ' (' + str(b_detail) + ')'}")
        print(f"  stripped:  {'self-lDDT %.6f' % after if after is not None else 'REFUSED (' + str(a_detail) + ')'}"
              f", {len(a_detail) if after is not None else 0} residues scored")
        report.append({
            "target": tgt, "entity_poly_seq_rows_dropped": n,
            "deposited_loads": before is not None,
            "deposited_detail": "" if before is not None else str(b_detail),
            "stripped_self_lddt": after, "path": str(dst)})
        if not ok:
            print(f"{tgt}: the stripped reference still does not load and "
                  f"self-score 1.0", file=sys.stderr)
            return 1

    rp = out / "ost_seqres_patch_report.tsv"
    with open(rp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(report[0]), delimiter="\t")
        w.writeheader()
        w.writerows(report)
    print(f"\nwritten: {rp}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
