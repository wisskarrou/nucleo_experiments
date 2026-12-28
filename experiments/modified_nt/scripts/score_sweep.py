#!/usr/bin/env python3
"""Score every prediction of every arm, keeping the WHOLE ScoreRecord.

Keeping only `tm` and `status` is not enough. `flags`, `coverage`, `identity`,
`n_ref_res`, `n_ref_chains`, `chain_map` and the provenance are what show that a
target was flagged SHORT_TARGET or CHAIN_MAP_AMBIGUOUS -- i.e. that its global
TM-score is not a fold quality at all. Without them, targets get dropped as
"failed to fold" on a number that never measured folding, as happened here to the
two ALKBH5 m6A complexes, the most on-topic targets in the study.

The fold gate here is `rmsd_c1p_kabsch`, not `tm`:
  * TM-score's d0 collapses below SHORT_TARGET_N (= 54, benchmark/scoring/score.py)
    residues, so an 8-mer cannot score much above 0.1 however good the model is;
  * a target with fewer than MIN_REF_RES modelled nucleotides is not gated at all,
    it is EXCLUDED for insufficient reference, which is a different verdict and is
    recorded as one.
Both numbers come from benchmark/scoring, so neither is a proxy.

Needs OpenStructure (benchmark/env/nucleo_ost.yml): the Kabsch RMSD channels and
lDDT both come through the full score_pair, which asserts the OST environment.
Run it on the scheduler, not a login node.
"""

import argparse
import csv
import hashlib
import json
import re
import statistics
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
REPO = HERE.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))

# modnt_<target>_<arm>, optionally followed by a condition suffix. Without a suffix
# the run is the original MSA-free series, named before there was a second
# condition; "_msa" is the series with alignments. The suffix is carried through as
# its own column and into every aggregation key, so the two are reported side by
# side and can never be averaged together -- pooling them is exactly what the
# experiment's own rules forbid. An unanchored or suffix-blind regex would instead
# have dropped every MSA run on the floor while still writing a scores.tsv that
# looked complete.
ARM_RE = re.compile(r"^modnt_([0-9a-z]+)_(declared|parent)(?:_(msa))?$")
NO_MSA = "nomsa"

MIN_REF_RES = 20        # below this a target is EXCLUDED, not gated
RMSD_GATE_A = 5.0       # C1' Kabsch RMSD, pre-registered fold gate

METRICS = ("tm", "lddt_ost", "lddt_ost_nostereo", "ilddt_ost", "rmsd_c1p_kabsch",
           "rmsd_allatom_kabsch", "frac_within_2A", "frac_within_4A", "dockq",
           "gdtts_ost", "model_clashes", "model_bad_bonds")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default=str(REPO / "runs"))
    ap.add_argument("--refs", default=str(HERE / "stage1_gates" / "refs_assembly1"))
    ap.add_argument("--out", default=str(HERE / "results" / "scores.tsv"))
    ap.add_argument("--tm-only", action="store_true",
                    help="skip OST (no lDDT, no Kabsch RMSD). Triage only: the fold "
                         "gate and the endpoint both need the full record.")
    ap.add_argument("--targets", nargs="*", default=None)
    # Run directories of superseded series sit beside the current ones under the
    # same $SCRATCH tree, and their arms carry their own names. Scoring them
    # against this series' references costs CPU and puts rows in the output that
    # belong to another input definition.
    ap.add_argument("--arms", nargs="*", default=None)
    ap.add_argument("--conditions", nargs="*", default=None,
                    help=f"which MSA conditions to score: {NO_MSA}, msa. Default: all found.")
    args = ap.parse_args()

    from scoring.score import score_pair

    # The compute-side checkout is an rsync mirror with no .git, so `git describe`
    # fails there and every row would record the scoring code as "unknown". push.sh
    # leaves the pushed commit in .pushed_rev for exactly this case.
    try:
        rev = subprocess.run(["git", "-C", str(REPO), "describe", "--always", "--dirty"],
                             capture_output=True, text=True, check=True).stdout.strip()
    except Exception:                                             # noqa: BLE001
        pushed = REPO / ".pushed_rev"
        rev = pushed.read_text().strip() if pushed.exists() else "unknown"

    rows = []
    for rundir in sorted(Path(args.runs).glob("modnt_*")):
        m = ARM_RE.match(rundir.name)
        if not m:
            print(f"skipped (name does not parse): {rundir.name}", file=sys.stderr)
            continue
        pid, arm = m.group(1), m.group(2)
        cond = m.group(3) or NO_MSA
        if args.targets and pid not in args.targets:
            continue
        if args.arms and arm not in args.arms:
            continue
        if args.conditions and cond not in args.conditions:
            continue
        ref = Path(args.refs) / f"{pid.upper()}.cif.gz"
        if not ref.exists():
            print(f"no reference for {pid}: {ref}", file=sys.stderr)
            continue

        # The input JSON each job copied beside its output, so a score is traceable
        # to the exact input that produced it. Two different definitions of the same
        # arm went under one label in the first run; a hash here makes that visible.
        # New layout is <run>/job_<id>/<target>/seed_*/...; the first series wrote
        # <run>/<target>/seed_*/... directly. Resolve `latest` when present so a
        # re-run is scored, never silently pooled with the job it replaced.
        jobdirs = sorted(d for d in rundir.glob("job_*") if d.is_dir())
        base = (rundir / "latest").resolve() if (rundir / "latest").is_symlink() \
            else (jobdirs[-1] if jobdirs else rundir)
        if jobdirs and len(jobdirs) > 1:
            print(f"note: {rundir.name} has {len(jobdirs)} jobs; scoring "
                  f"{base.name} only", file=sys.stderr)
        inp = base / f"{arm}.json"
        inp_sha = sha256(inp) if inp.exists() else ""
        metas = sorted(base.glob("job_*.meta"))
        if len(metas) > 1:
            print(f"WARNING: {rundir.name} holds {len(metas)} job metas -- a re-run "
                  f"overwrote the previous one in place; structures cannot be "
                  f"attributed to a job", file=sys.stderr)

        preds = sorted(base.glob("*/seed_*/predictions/*_sample_*.cif"))
        if not preds:
            print(f"WARNING: no predictions under {rundir.name}", file=sys.stderr)
            continue
        ref_sha = sha256(ref)
        for p in preds:
            sm = re.search(r"seed_(\d+)_sample_(\d+)\.cif$", p.name)
            if not sm:
                continue
            r = score_pair(p, ref, target_key=pid, method="nucleo_post_casp",
                           condition=f"{arm}+{cond}", tm_only=args.tm_only)
            row = {
                "target": pid, "arm": arm, "condition": cond,
                "seed": sm.group(1), "sample": sm.group(2),
                "coverage": r.coverage, "identity": r.identity,
                "n_model_res": r.n_model_res, "n_ref_res": r.n_ref_res,
                "n_matched": r.n_matched,
                "n_model_chains": r.n_model_chains, "n_ref_chains": r.n_ref_chains,
                "chain_map_source": r.chain_map_source,
                "chain_map": json.dumps(r.chain_map) if r.chain_map else "",
                "flags": ";".join(r.flags), "ost_status": r.ost_status,
                "model": str(p), "model_sha256": sha256(p)[:16],
                "reference": str(ref), "reference_sha256": ref_sha[:16],
                "input_sha256": inp_sha[:16], "code_rev": rev,
                "job_dir": base.name,
                "usalign": getattr(r.provenance, "usalign_version", ""),
                "ost_version": getattr(r.provenance, "ost_version", ""),
            }
            for name in METRICS:
                mv = getattr(r, name, None)
                if mv is None:
                    continue
                row[name] = "" if mv.value is None else f"{mv.value:.5f}"
                row[f"{name}_status"] = mv.status.value
            rows.append(row)
        print(f"{rundir.name}: {len(preds)} samples", file=sys.stderr)

    if not rows:
        print("no rows scored", file=sys.stderr)
        return 1

    fields = list(dict.fromkeys(k for r in rows for k in r))
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)

    # ---- the fold gate, reported but not applied here -----------------------
    print(f"\n{'target':8s} {'cond':6s} {'n_ref':>6s} {'chains':>6s} {'verdict':<26s} flags")
    by_t = defaultdict(list)
    for r in rows:
        by_t[(r["target"], r["condition"])].append(r)
    gate = {}
    for (t, c), rs in sorted(by_t.items()):
        n_ref = max(int(x["n_ref_res"] or 0) for x in rs)
        n_ch = max(int(x["n_ref_chains"] or 0) for x in rs)
        vals = [float(x["rmsd_c1p_kabsch"]) for x in rs
                if x.get("rmsd_c1p_kabsch") and x["arm"] == "declared"]
        flags = sorted({f for x in rs for f in x["flags"].split(";") if f})
        if n_ref < MIN_REF_RES:
            v = f"EXCLUDED insufficient ref"
        elif not vals:
            v = "NO_RMSD (tm_only?)"
        else:
            best = min(vals)
            v = (f"{'PASS' if best <= RMSD_GATE_A else 'FAIL'} "
                 f"rmsd_c1p={best:.2f}A")
        gate[(t, c)] = v
        print(f"{t:8s} {c:6s} {n_ref:6d} {n_ch:6d} {v:<26s} {','.join(flags)}")

    # ---- per target-arm summary --------------------------------------------
    for metric in ("rmsd_c1p_kabsch", "lddt_ost", "tm"):
        agg = defaultdict(list)
        for r in rows:
            if r.get(metric):
                agg[(r["target"], r["arm"], r["condition"])].append(float(r[metric]))
        if not agg:
            continue
        print(f"\n== {metric} ==")
        print(f"{'target':8s} {'arm':10s} {'cond':6s} {'n':>3s} {'mean':>8s} {'sd':>7s} "
              f"{'seed-SE':>8s}")
        for t in sorted({a for a, _, _ in agg}):
            for a, c in sorted({(b, c) for x, b, c in agg if x == t}):
                v = agg[(t, a, c)]
                per_seed = defaultdict(list)
                for r in rows:
                    if (r["target"] == t and r["arm"] == a and r["condition"] == c
                            and r.get(metric)):
                        per_seed[r["seed"]].append(float(r[metric]))
                sm = [statistics.mean(x) for x in per_seed.values()]
                se = (statistics.stdev(sm) / len(sm) ** 0.5) if len(sm) > 1 else 0.0
                print(f"{t:8s} {a:10s} {c:6s} {len(v):3d} {statistics.mean(v):8.4f} "
                      f"{statistics.stdev(v) if len(v) > 1 else 0:7.4f} {se:8.4f}")
    print(f"\nwritten: {out}")
    print("The gate above is reported, not applied. Applying it, and the "
          "per-residue endpoint, are in analyse.py.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
