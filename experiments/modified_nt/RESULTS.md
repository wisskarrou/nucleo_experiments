# Pilot run 1 — fold-quality gate only

**This is not the experiment's result.** The endpoint (shared-atom per-residue lDDT) is not
computed yet: OpenStructure is installed on neither machine, so `lddt_ost` and anything derived
from it are unavailable. What follows is the `tm` fold gate, which decides which targets are
eligible for local analysis at all.

- Code revision: `0d3e76c+dirty` (recorded in each run's `job_<id>.meta` on Jean Zay)
- Runs: `$SCRATCH/nucleo_runs/modnt_<target>_<arm>/`, pulled to `runs/` (git-ignored)
- Conditions: `nucleo_post_casp`, `--use_msa False`, templates off, no relax (scored raw),
  seeds 101–105 × `N_sample 5` = 25 samples per target-arm
- Metric: `benchmark/scoring` `tm` (US-align 20241108, C1′, reference-normalised). Authoritative,
  but **blind to this experiment's question** — it cannot see a methyl.
- 18 jobs, 0 errors, 450 structures scored.

## Fold gate

| target | RNA | arm | mean tm | sd | verdict |
|---|---|---|---|---|---|
| 9s1d | 62 nt, RNA-only | declared / parent / sham | 0.910 / 0.884 / 0.907 | 0.037 | **usable** |
| 9sfq | tRNA-Tyr + synthetase | declared / parent / sham | 0.725 / 0.767 / 0.728 | 0.040 | **usable** |
| 13fn | tRNA + TsaB/TsaD | declared / parent / sham | 0.700 / 0.710 / 0.692 | 0.032 | **usable** |
| 11zj | AGO2 RISC | declared / parent / sham | 0.407 / 0.424 / 0.428 | 0.018 | marginal |
| 13fk | 32 nt + methyltransferase | declared / parent | 0.163 / 0.163 | 0.010 | **failed** |
| 21hp | 40 nt + ALKBH5 | declared / parent | 0.067 / 0.065 | 0.013 | **failed** |
| 21km | 24 nt + ALKBH5 | declared / parent | 0.055 / 0.058 | 0.024 | **failed** |

Three of seven targets did not fold. All three are a short RNA bound to a large protein, predicted
MSA-free; the complex is simply wrong, and a local metric computed inside it would measure fold
error, not chemistry. They are excluded from local analysis under the pre-registered gate. They are
also the three targets for which no sham position could be matched, so they contribute nothing to
the null either.

## Paired declared − parent at the fold level

| target | Δ tm |
|---|---|
| 9s1d | +0.0257 |
| 21hp | +0.0027 |
| 13fk | +0.0001 |
| 21km | −0.0033 |
| 13fn | −0.0102 |
| 11zj | −0.0174 |
| 9sfq | −0.0422 |
| **mean** | **−0.0064 (sd 0.0207, n=7)** |

**No conclusion is drawn from this.** Three reasons:

1. `tm` is the wrong instrument — it is C1′-only and cannot see the chemistry being manipulated.
   A null here is expected whether or not the declaration channel does anything.
2. The pilot is underpowered by design and **cannot produce a negative result** (pre-registered in
   `README.md`). At sd 0.0207 the detectable effect at 80% power with n=7 is ≈0.031 tm.
3. The sham arm shows shifts of the same magnitude as the treatment. At 9sfq, declared (0.725) and
   sham (0.728) sit together and parent (0.767) sits apart — consistent with re-tokenising any
   position costing ≈0.04 tm regardless of chemistry. At 11zj the pattern does not repeat. This is
   exactly the confound the sham arm exists to expose, and with n=3 shams it is not yet quantified.

## What the pilot does deliver: variance

Per-sample sd within a target-arm: 0.010–0.040 tm. Paired per-target sd of declared − parent:
0.0207. For a fold-level Δ of 0.02, `n = 2·(1.96+0.84)²·SD²/Δ² ≈ 17` targets. The natural-stratum
pool has 46 complex targets, but most exceed the token budget once their protein partners are
counted, so reaching n=17 at this size range is not yet demonstrated.

## Blockers before the endpoint can be measured

1. **OpenStructure is absent on both machines.** `benchmark/env/nucleo_ost.yml` pins 2.11.1 and
   `benchmark/scoring/tools.py:76` enforces it. Without it there is no `lddt_ost`, no per-residue
   lDDT, and so no shared-atom contrast — the actual endpoint.
2. **MSA-free prediction is too weak for protein–RNA complexes at this size.** Three targets lost.
   Either an MSA route is needed (no rMSA or protein MSA database is available for new targets), or
   the stratum must shift to targets where the RNA folds without one.
3. **The sham arm is thin** (3 of 7 targets). Targets with a single modification and no matched
   canonical partner cannot supply a null.

## Files

```
results/scores_tm.tsv      450 rows: target, arm, seed, sample, tm, status, model path
inputs/<target>/{declared,parent,sham}.json
inputs/build_report.tsv    includes CCD substitutions (9sfq position 64, A1I9V -> U)
stage1_gates/              code_gates.tsv, target_gates.tsv, ccd_available_on_jz.txt
scripts/                   stage0_target_table.py, stage1_gates.py, build_inputs.py,
                           predict_arm.slurm, score_tm_sweep.py
```
