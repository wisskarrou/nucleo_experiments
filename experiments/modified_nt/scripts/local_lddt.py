#!/usr/bin/env python3
"""Per-residue lDDT from structures ALREADY on disk. No prediction re-run.

The endpoint of this study is per-residue, not per-target: a global lDDT over
9S1D's 62 residues cannot say whether its 3 modified residues were placed well,
because 3 residues move the global mean by at most about 0.005. Everything
measured so far is therefore blind to the thing being studied.

This needs no new prediction. The models are written .cif files under
$SCRATCH/nucleo_runs/; lDDT is a function of (model, reference), so the
per-residue channel is obtained by asking OST for it on the same files. The cost
is CPU on the scoring node, not GPU.

It reuses `scoring.tools.run_ost`'s flags exactly, with `--local-lddt` added
(which is not in OST_FORBIDDEN), and ASSERTS that the global lDDT from this run
equals `benchmark/scoring`'s `lddt_ost` for the same pair. If they disagree the
per-residue numbers are from a different computation than the authority's and must
not be used -- so the assertion is the point of the script, not decoration.

    python local_lddt.py --model M.cif --reference R.cif.gz --mods 7,19,34
"""

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--mods", default="", help="comma-separated modified positions")
    ap.add_argument("--keep", default="", help="directory to keep the OST json in")
    args = ap.parse_args()

    from scoring import tools
    from scoring.score import score_pair

    model, ref = Path(args.model), Path(args.reference)

    # 1. the authority's number, for the assertion
    rec = score_pair(model, ref)
    authority = rec.lddt_ost.value
    print(f"benchmark/scoring lddt_ost = {authority}")
    if authority is None:
        print("authority returned no lDDT; stopping", file=sys.stderr)
        return 1

    # 2. the same OST call, plus --local-lddt
    work = Path(args.keep) if args.keep else Path(tempfile.mkdtemp())
    work.mkdir(parents=True, exist_ok=True)
    out_json = work / "ost_local.json"
    flags = list(tools.OST_BASE_FLAGS) + ["--local-lddt"]
    bad = tools.OST_FORBIDDEN.intersection(flags)
    if bad:
        raise RuntimeError(f"forbidden OST flags: {bad}")
    cmd = [tools.OST_BIN, "compare-structures", "-m", str(model), "-r", str(ref),
           "-o", str(out_json)] + flags
    print(f"$ {' '.join(str(c) for c in cmd)}")
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    if p.returncode != 0:
        print(p.stdout[-2000:]); print(p.stderr[-2000:], file=sys.stderr)
        return 1
    d = json.loads(out_json.read_text())

    # 3. the assertion
    glob_l = d.get("lddt")
    print(f"this run's global lddt     = {glob_l}")
    if glob_l is None or abs(glob_l - authority) > 1e-6:
        print(f"MISMATCH: {glob_l} vs authority {authority}. The per-residue values "
              f"come from a different computation; do not use them.", file=sys.stderr)
        return 1
    print("global lDDT agrees with benchmark/scoring -> per-residue values are from "
          "the same computation\n")

    # 4. per-residue, split by modified vs canonical
    local = d.get("local_lddt")
    if not local:
        print(f"no local_lddt in the output; keys = {sorted(d)}", file=sys.stderr)
        return 1
    mods = {int(x) for x in args.mods.split(",") if x.strip()}
    rows = []
    for chain, per_res in (local.items() if isinstance(local, dict) else []):
        for resnum, val in (per_res.items() if isinstance(per_res, dict) else []):
            rows.append((chain, int(resnum), val))
    if not rows:
        print(f"local_lddt present but not parsed; type={type(local)} "
              f"sample={str(local)[:300]}", file=sys.stderr)
        return 1

    m = [v for _, n, v in rows if n in mods and v is not None]
    c = [v for _, n, v in rows if n not in mods and v is not None]
    import statistics as st
    print(f"residues scored: {len(rows)}  modified: {len(m)}  canonical: {len(c)}")
    if m:
        print(f"  modified  mean {st.mean(m):.4f}  median {st.median(m):.4f}  n={len(m)}")
    if c:
        print(f"  canonical mean {st.mean(c):.4f}  median {st.median(c):.4f}  n={len(c)}")
    if m and c:
        print(f"  difference (modified - canonical) = {st.mean(m) - st.mean(c):+.4f}")
        print("  NOTE: confounded by position. Modifications sit at conserved, often")
        print("  buried sites, not random ones. The control is the PARENT arm at the")
        print("  SAME positions, which is what makes parent worth having.")
    if args.keep:
        print(f"\nkept: {out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
