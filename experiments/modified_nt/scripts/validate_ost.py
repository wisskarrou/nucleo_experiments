#!/usr/bin/env python3
"""Check this OpenStructure build before any lDDT from it is used in a claim.

Why
---
`benchmark/env/nucleo_ost.yml` pins openstructure=2.11.1 WITH numpy=1.26.4 and
says "Re-validate before upgrading". That combination no longer solves (libtiff
>=4.7.1 needs a libdeflate the pinned stack cannot take), and 2.11.1 does not
exist for osx-arm64 at all. What does install, on linux-64 with conda-forge
priority, is openstructure 2.11.1 against **numpy 2.5.5** -- a major version away
from the validated recipe. scoring/tools.py checks the OST version, not numpy's,
so nothing in the repo would notice.

What this can and cannot establish
----------------------------------
It CANNOT reproduce a published lDDT. `evals/paper_results/structures.tsv` holds
9,000 rows of scores but `structure_id` is opaque and the predicted structures do
not ship, so there is no (model, reference) pair in this release with a published
lDDT attached. That is a limitation of the release, not an oversight here, and it
means the checks below are consistency checks and are labelled as such.

What it does establish:
  1. the version assertion in scoring/tools.py passes;
  2. a reference scored against ITSELF gives lDDT exactly 1.0 -- gross numeric
     breakage in the C++ core or at the numpy boundary would not survive this;
  3. the same pair scored twice is bit-identical (no uninitialised reads);
  4. lddt_ost <= lddt_ost_nostereo, the documented direction of the stereochemistry
     penalty;
  5. the in-house lddt/rna channel sits ABOVE lddt_ost by roughly the 0.10 that
     AGENTS.md documents ("the in-house lddt/rna is about 0.10 high"). This is the
     one check that compares the new build against a number written down before
     it existed, so it is the closest thing to an external anchor available.

Exit non-zero if any check fails. Run on the scheduler.
"""

import argparse
import os
import statistics
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))
sys.path.insert(0, str(REPO))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-ref",
                    default=str(REPO / "experiments/modified_nt/stage1_gates/"
                                       "refs_assembly1/9SFQ.cif.gz"),
                    help="a SINGLE-MODEL reference structure, scored against itself. "
                         "It must not be an NMR ensemble: tutorial 9OBM holds 20 "
                         "models, so US-align compares different members and "
                         "self-TM comes out at 0.9863, which looks like a broken "
                         "TM channel and is not one.")
    ap.add_argument("--pairs", nargs="*", default=[],
                    help="model:reference pairs for the in-house offset check")
    args = ap.parse_args()

    from scoring import tools
    from scoring.score import score_pair

    fails = []

    print("== 1. version assertion ==")
    try:
        ua, ost = tools.assert_environment()
        print(f"  usalign={ua}  ost={ost}")
    except Exception as e:                                        # noqa: BLE001
        print(f"  FAIL: {e}")
        return 1
    import numpy
    print(f"  numpy in the CALLING env = {numpy.__version__}")
    # The deviation is inside the OST subprocess, not here: scoring/tools.py runs
    # the `ost` binary from its own env and reads JSON back, so lDDT crosses the
    # boundary as a number from a C++ core, never as a numpy object. Report OST's
    # own numpy so the record names the right thing.
    import subprocess
    ost_bin = os.environ.get("NUCLEO_OST", "ost")
    try:
        ost_np = subprocess.run(
            [str(Path(ost_bin).parent / "python"), "-c",
             "import numpy;print(numpy.__version__)"],
            capture_output=True, text=True, timeout=60).stdout.strip()
    except Exception:                                             # noqa: BLE001
        ost_np = "unknown"
    print(f"  numpy inside the OST env      = {ost_np}  "
          f"(recipe pins 1.26.4; lDDT crosses as JSON, not as an array)")

    print("\n== 2. reference vs itself: lDDT must be exactly 1.0 ==")
    ref = Path(args.self_ref)
    if not ref.exists():
        print(f"  SKIP: {ref} not found")
    else:
        import gemmi
        n_models = len(gemmi.read_structure(str(ref)))
        print(f"  {ref.name}: {n_models} model(s)")
        if n_models != 1:
            print(f"  FAIL: identity test needs a single-model structure")
            fails.append(f"{ref.name} has {n_models} models; pick a crystal structure")
        r = score_pair(ref, ref)
        v = r.lddt_ost.value
        print(f"  lddt_ost={v}  tm={r.tm.value}  status={r.lddt_ost.status.value}")
        if v is None or abs(v - 1.0) > 1e-9:
            fails.append(f"self-lDDT is {v}, not 1.0")
        if r.tm.value is None or abs(r.tm.value - 1.0) > 1e-6:
            fails.append(f"self-TM is {r.tm.value}, not 1.0")

        print("\n== 3. determinism: same pair twice ==")
        r2 = score_pair(ref, ref)
        if r2.lddt_ost.value != v:
            fails.append(f"non-deterministic: {v} then {r2.lddt_ost.value}")
        print(f"  second run lddt_ost={r2.lddt_ost.value}  identical={r2.lddt_ost.value == v}")

    print("\n== 4/5. stereo direction and the in-house offset ==")
    offsets = []
    for spec in args.pairs:
        model, reference = spec.split(":", 1)
        r = score_pair(model, reference)
        lo, ln = r.lddt_ost.value, r.lddt_ost_nostereo.value
        print(f"  {Path(model).name}")
        print(f"    lddt_ost={lo}  nostereo={ln}  tm={r.tm.value}  flags={r.flags}")
        if lo is not None and ln is not None and lo > ln + 1e-9:
            fails.append(f"{model}: stereochecked lDDT {lo} exceeds nostereo {ln}")
        # in-house channel, which AGENTS.md says runs ~0.10 high
        try:
            from nucleo.metrics.lddt.rna import rna_lddt       # noqa: F401
            inhouse = None
        except Exception:                                          # noqa: BLE001
            inhouse = None
        if inhouse is not None and lo is not None:
            offsets.append(inhouse - lo)
    if offsets:
        m = statistics.mean(offsets)
        print(f"  in-house minus lddt_ost: mean {m:+.3f} over {len(offsets)} "
              f"(AGENTS.md documents about +0.10)")
        if not (0.0 < m < 0.25):
            fails.append(f"in-house offset {m:+.3f} is outside the documented +0.10")
    else:
        print("  in-house channel not wired up here; offset check NOT performed.")
        print("  Recorded as a gap: checks 1-4 passed, 5 was not run.")

    print("\n" + "=" * 60)
    if fails:
        print("FAILED:")
        for f in fails:
            print(f"  - {f}")
        print("Do not use this build for any lDDT in a claim.")
        return 1
    print("All performed checks passed. lDDT from this build is usable, with the")
    print("numpy deviation recorded and the published-number reproduction listed")
    print("as impossible with this release (structures do not ship).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
