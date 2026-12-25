#!/usr/bin/env python3
"""Fold-quality gate: benchmark/scoring `tm` for every sample of every target-arm.

This is NOT the experiment's endpoint. `tm` is C1'-only and reference-normalised,
so it is blind to a methyl or a 2'-O-methyl; it is here to decide which targets
folded well enough for a local analysis to mean anything, and to show whether the
arms differ at the fold level at all.

Primary statistic is the mean over all samples (not best-of-N, whose ranker is
pLDDT and is not comparable across arms with different token counts).

Writes scores_tm.tsv: one row per (target, arm, seed, sample).
"""

import argparse
import csv
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
REPO = HERE.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default=str(REPO / "runs"))
    ap.add_argument("--refs", default=str(HERE / "stage1_gates" / "refs"))
    ap.add_argument("--out", default=str(HERE / "results" / "scores_tm.tsv"))
    args = ap.parse_args()

    from scoring.score import score_tm

    rows = []
    for rundir in sorted(Path(args.runs).glob("modnt_*")):
        m = re.match(r"modnt_(\w+)_(declared|parent|sham)$", rundir.name)
        if not m:
            continue
        pid, arm = m.group(1), m.group(2)
        ref = Path(args.refs) / f"{pid.upper()}.cif.gz"
        if not ref.exists():
            print(f"no reference for {pid}", file=sys.stderr)
            continue
        preds = sorted(rundir.glob("*/seed_*/predictions/*_sample_*.cif"))
        for p in preds:
            sm = re.search(r"seed_(\d+)_sample_(\d+)\.cif$", p.name)
            if not sm:
                continue
            mv = score_tm(p, ref)
            rows.append(dict(
                target=pid, arm=arm, seed=sm.group(1), sample=sm.group(2),
                tm="" if mv.value is None else f"{mv.value:.5f}",
                status=mv.status.value, detail=mv.detail or "", model=str(p),
            ))
        print(f"{rundir.name}: {len(preds)} samples", file=sys.stderr)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)

    # summary: mean over all samples, per target and arm
    agg = defaultdict(list)
    for r in rows:
        if r["tm"]:
            agg[(r["target"], r["arm"])].append(float(r["tm"]))
    targets = sorted({t for t, _ in agg})
    print(f"\n{'target':8s} {'arm':9s} {'n':>3s} {'mean tm':>8s} {'sd':>7s} {'min':>6s} {'max':>6s}")
    for t in targets:
        for a in ("declared", "parent", "sham"):
            v = agg.get((t, a))
            if not v:
                continue
            sd = statistics.stdev(v) if len(v) > 1 else 0.0
            print(f"{t:8s} {a:9s} {len(v):3d} {statistics.mean(v):8.4f} {sd:7.4f} {min(v):6.3f} {max(v):6.3f}")
    print("\npaired declared - parent, mean over samples (fold level only):")
    diffs = []
    for t in targets:
        d, p = agg.get((t, "declared")), agg.get((t, "parent"))
        if d and p:
            delta = statistics.mean(d) - statistics.mean(p)
            diffs.append(delta)
            print(f"  {t:8s} {delta:+.4f}")
    if len(diffs) > 1:
        print(f"  mean {statistics.mean(diffs):+.4f}  sd {statistics.stdev(diffs):.4f}  n={len(diffs)}")
    print(f"\nwritten: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
