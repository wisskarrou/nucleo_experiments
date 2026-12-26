#!/usr/bin/env python3
"""Which CCD codes can the RUN actually build? Ask the loader, on the compute host.

Gate B1 claimed to answer this and did not. It tested whether RCSB serves a
definition (`files.rcsb.org/ligands/download/<code>.cif`), which is true for every
real code, so `b1_buildable` was True for all 75 and the gate printed
"absent from the CCD: 0". The failure it was meant to catch is real:
`ccd.get_component_atom_array` (nucleo/data/core/ccd.py:130-134) logs a warning and
returns None for a code the cache lacks, and `json_parser` (line 293) then does
`residue.res_id[:]` on it and raises AttributeError.

The guard downstream was inert too: its list of available codes was written with
ALL 75 codes, the missing ones included, so `if available and u not in available`
never fired.

This script calls the real loader, with the real config, on the machine that will
run the prediction. Run it THERE (it is read-only and cheap, so a login node is
acceptable; nothing else about this study is).

    python experiments/modified_nt/scripts/check_run_ccd.py \
        --codes-from experiments/modified_nt/stage1_gates/code_gates.tsv \
        --out experiments/modified_nt/stage1_gates/ccd_in_run_cache.txt
"""

import argparse
import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent.parent
sys.path.insert(0, str(REPO))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--codes-from", required=True,
                    help="code_gates.tsv (column 'code'), or a file of codes")
    ap.add_argument("--out", required=True)
    ap.add_argument("--details", default="",
                    help="optional TSV with per-code atom count, mol_type, one_letter")
    args = ap.parse_args()

    src = Path(args.codes_from)
    text = src.read_text()
    if "\t" in text.splitlines()[0]:
        codes = [r["code"].strip().upper()
                 for r in csv.DictReader(src.open(), delimiter="\t") if r.get("code")]
    else:
        codes = [ln.strip().upper() for ln in text.split() if ln.strip()]
    codes = sorted(set(codes))

    from configs.configs_data import data_configs                      # noqa: E402
    from nucleo.data.core import ccd                                   # noqa: E402

    print(f"components : {data_configs['ccd_components_file']}")
    print(f"supplement : {data_configs.get('ccd_custom_components_file')}")
    print(f"custom CCD enabled: {ccd._custom_ccd_enabled()}")
    print(f"codes to test: {len(codes)}\n")

    ok, bad, rows = [], [], []
    for code in codes:
        try:
            arr = ccd.get_component_atom_array(code, keep_leaving_atoms=True,
                                               keep_hydrogens=False)
        except Exception as e:                                        # noqa: BLE001
            arr = None
            print(f"  {code}: raised {type(e).__name__}: {e}", file=sys.stderr)
        if arr is None:
            bad.append(code)
            rows.append({"code": code, "buildable": "False"})
            continue
        ok.append(code)
        rows.append({
            "code": code, "buildable": "True", "n_atoms": len(arr),
            "mol_type": ccd.get_mol_type(code),
            "one_letter": ccd.get_one_letter_code(code) or "",
        })

    Path(args.out).write_text("".join(f"{c}\n" for c in ok))
    print(f"\nbuildable        : {len(ok)}")
    print(f"NOT buildable    : {len(bad)}")
    if bad:
        print(f"  {' '.join(bad)}")
        print("  -> these are substituted by their parent base in EVERY arm, or")
        print("     recovered by extending the supplement (scripts/build_ccd_supplement.py)")
    print(f"written: {args.out}")

    if args.details:
        fields = ["code", "buildable", "n_atoms", "mol_type", "one_letter"]
        with Path(args.details).open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                               lineterminator="\n", restval="")
            w.writeheader()
            w.writerows(rows)
        print(f"written: {args.details}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
