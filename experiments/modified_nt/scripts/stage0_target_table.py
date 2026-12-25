#!/usr/bin/env python3
"""Stage 0: candidate target table for the modified-nucleotide study.

Input:  stage0_targets/rcsb_all_meta.json  (RCSB GraphQL dump of every RNA-containing
        PDB entry released after the train_pdb cutoff 2025-06-30)
Output: stage0_targets/candidates.tsv      (one row per entry, every filter as a column)

Nothing is dropped silently: each entry carries boolean filter columns and a `verdict`,
so the counts at every stage are recoverable from the file itself.

Filters follow the referee report:
  - exclude the 60 ids of the paper's evaluation set (the released checkpoint was
    selected against that window)
  - N / UNK are unknown residues, not modifications
  - token budget must count per-atom tokenisation of modified residues (parser.py
    add_centre_atom_mask), not nucleotide count
  - exclude NMR (benchmark/scoring takes the first state only)
  - record chain composition; it must be fixed per target and identical across arms
"""

import argparse
import collections
import csv
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
REPO = HERE.parent.parent

# Residues that are "non-canonical" in the sequence string but are not modifications.
UNKNOWN_CODES = {"N", "UNK", "X", "DN"}

# Rough atom count of a modified ribonucleotide, used only to budget tokens.
# A modified residue is tokenised per atom, so it costs ~ATOMS_PER_MOD tokens, not 1.
ATOMS_PER_MOD = 22


PDB_ID_RE = re.compile(r"^[0-9][a-z0-9]{3}$")


def load_eval_ids() -> set[str]:
    """PDB ids of the paper's evaluation set that can actually be excluded.

    Only the 27 EXTERNAL ids are PDB ids. `eval_internal_ids.txt` holds CODENAMES
    (argholo, ba23precat, tc19z, mol105, ...), which can never match a pdb_id, so
    an earlier version of this function silently excluded 27 of 60 while the
    experiment's write-up claimed 60. There is no codename -> deposit mapping in
    this release: `evals/structure_internal/targets.tsv` has a `deposit` column and
    it is empty for all 33 rows, and references ship for only 5 of them.

    So the 33 internal targets CANNOT be excluded by id, and any overlap between
    them and a post-cutoff candidate pool is unverifiable here. That is a recorded
    limitation of the target funnel, not something this function can fix; it
    returns what is genuinely excludable and reports the rest.
    """
    ids, codenames = set(), set()
    for name in ("eval_internal_ids.txt", "eval_external_ids.txt"):
        p = REPO / "configs" / "resources" / name
        for line in p.read_text().split():
            s = line.strip().lower()
            if not s:
                continue
            base = s[:-4] if s.endswith("mono") else s
            if PDB_ID_RE.match(base):
                ids.add(base)
                ids.add(s)
            else:
                codenames.add(s)
    if codenames:
        print(f"NOTE: {len(codenames)} evaluation targets are codenames with no "
              f"deposit id in this release and CANNOT be excluded by pdb_id: "
              f"{sorted(codenames)[:6]}{' ...' if len(codenames) > 6 else ''}",
              file=sys.stderr)
        print(f"      excluding {len(ids & {i for i in ids if PDB_ID_RE.match(i)})} "
              f"real pdb ids; overlap with the internal set is unverifiable.",
              file=sys.stderr)
    return ids


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--meta", default=str(HERE / "stage0_targets" / "rcsb_all_meta.json"))
    ap.add_argument("--out", default=str(HERE / "stage0_targets" / "candidates.tsv"))
    ap.add_argument("--max-tokens", type=int, default=2048)
    ap.add_argument("--max-res", type=float, default=3.5)
    args = ap.parse_args()

    eval_ids = load_eval_ids()
    entries = json.loads(Path(args.meta).read_text())

    rows = []
    for e in entries:
        ei = e.get("rcsb_entry_info") or {}
        res_list = ei.get("resolution_combined") or []
        res = res_list[0] if res_list else None
        method = ei.get("experimental_method") or ""

        rna_nt = 0
        mods = collections.Counter()
        unknown = collections.Counter()
        for pe in e.get("polymer_entities") or []:
            ep = pe.get("entity_poly") or {}
            if ep.get("rcsb_entity_polymer_type") != "RNA":
                continue
            seq = ep.get("pdbx_seq_one_letter_code") or ""
            ncopy = (pe.get("rcsb_polymer_entity") or {}).get("pdbx_number_of_molecules") or 1
            for code in re.findall(r"\((\w+)\)", seq):
                if code in UNKNOWN_CODES:
                    unknown[code] += ncopy
                else:
                    mods[code] += ncopy
            rna_nt += len(re.sub(r"\(\w+\)", "X", seq)) * ncopy

        n_mod = sum(mods.values())
        n_prot = ei.get("polymer_entity_count_protein") or 0
        n_dna = ei.get("polymer_entity_count_DNA") or 0
        # token estimate: canonical RNA residues 1 token each, modified ~ATOMS_PER_MOD each
        est_tokens = (rna_nt - n_mod) + n_mod * ATOMS_PER_MOD

        pdb_id = e["rcsb_id"].lower()
        f = {}
        f["has_mod"] = n_mod > 0
        f["not_eval"] = pdb_id not in eval_ids
        f["not_nmr"] = "NMR" not in method.upper()
        f["has_res"] = res is not None
        f["res_ok"] = res is not None and res <= args.max_res
        f["tokens_ok"] = 0 < est_tokens <= args.max_tokens
        f["no_unknown_only"] = n_mod > 0  # mods already exclude N/UNK

        verdict = "pass" if all(f.values()) else ",".join(k for k, v in f.items() if not v)

        rows.append(
            dict(
                pdb_id=pdb_id,
                date=(e.get("rcsb_accession_info") or {}).get("initial_release_date", "")[:10],
                method=method,
                resolution="" if res is None else f"{res:.2f}",
                rna_nt=rna_nt,
                n_mod=n_mod,
                n_unknown=sum(unknown.values()),
                est_tokens=est_tokens,
                n_protein_entities=n_prot,
                n_dna_entities=n_dna,
                composition="rna_only" if (n_prot == 0 and n_dna == 0) else "complex",
                mod_codes=";".join(f"{c}:{n}" for c, n in sorted(mods.items())),
                verdict=verdict,
                title=(e.get("struct") or {}).get("title", "").replace("\t", " ")[:120],
            )
        )

    rows.sort(key=lambda r: (r["verdict"] != "pass", r["est_tokens"]))
    out = Path(args.out)
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    npass = sum(1 for r in rows if r["verdict"] == "pass")
    print(f"entries considered: {len(rows)}")
    print(f"  with >=1 in-chain modification (N/UNK excluded): {sum(1 for r in rows if r['n_mod'])}")
    print(f"  passing every Stage 0 filter: {npass}")
    reasons = collections.Counter()
    for r in rows:
        if r["verdict"] != "pass":
            for k in r["verdict"].split(","):
                reasons[k] += 1
    print("  rejection reasons (entries may fail several):", reasons.most_common())
    comp = collections.Counter(r["composition"] for r in rows if r["verdict"] == "pass")
    print("  passing by composition:", dict(comp))
    print(f"written: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
