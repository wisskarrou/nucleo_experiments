# Shared context for the modified-nucleotide experiment

Read this first, then the task file for your thread (`A_rnacoder.md` or `B_scoring.md`).
Read `/Users/wissam/nucleo/CLAUDE.md` and `AGENTS.md` too — they are the rules, this is the
state.

Revision when written: `7907331`. Date: 2026-12-25.

---

## 1. The question, and where it stands

**Does Nucleo predict modified nucleotides as well as standard A/C/G/U?**

Three arms, built by `scripts/build_inputs.py`:

| arm | input |
|---|---|
| `declared` | true modification codes at deposited positions |
| `parent` | modifications stripped; model sees plain A/C/G/U |
| `sham` | **abandoned** — a real modification at a canonical position; confounds re-tokenisation, extra atoms and wrong chemistry at once. 21 arms were run before this was understood; do not revive it |

**Settled:** modified residues score lower than canonical residues in every target and both
arms, on per-residue lDDT. First series, 25 structures/arm, raw reference:

| target | declared mod/canon/Δ | parent Δ |
|---|---|---|
| 9S1D | 0.9136 / 0.9452 / −0.0317 | −0.0511 |
| 11ZJ | 0.5910 / 0.6725 / −0.0815 | −0.1020 |
| 9J5P | 0.1745 / 0.7767 / −0.6022 | −0.6754 |
| 13FN | 0.0892 / 0.6842 / −0.5950 | — |
| 9SFQ | 0.6007 / 0.6348 / −0.0341 | +0.0067 |

**Open, and probably an artefact:** `declared` has a smaller deficit than `parent`. Against
shared-atom references the sign *reverses* at 9S1D (parent −0.0084 vs declared −0.0317). See
§4.

**Two confounds, both live:**
1. *Positional* — modifications sit in flexible loops (T6A at tRNA position 37), canonical
   baseline includes rigid stems. Not controlled.
2. *Missing-atom* — for `declared` vs `parent` only; see §4.

---

## 2. Machines, and how to run anything

| where | what |
|---|---|
| this laptop, macOS arm64, env `nucleo_mac` | authoring, input building, analysis |
| Jean Zay, `ssh jz2`, Slurm | every prediction and every score |

`bash scripts/jz/push.sh` mirrors the checkout; `sbatch` from
`$SCRATCH/nucleo_experiments`. Outputs land in `$SCRATCH/nucleo_runs/<run>/job_<id>/`
with a `latest` symlink.

**Accounts: `wnk@h100` and `wnk@v100` only. There is no `@cpu` allocation,** so CPU work
cannot use `cpu_p1`. Two routes:

- `prepost` + `--account=wnk@v100` — correct but often 300+ jobs deep (5 h waits).
- `gpu_p13` + `--gres=gpu:1 --qos=qos_gpu-dev --account=wnk@v100` — starts in seconds
  (~31 idle nodes). Wastes a V100 on CPU work; acceptable for a 20-minute scoring job and
  what `scripts/per_residue.slurm` now uses.

### Hardware ceiling, measured

Probes on one H100 (80 GB), peak memory not live samples:

| tokens | peak | result |
|---|---|---|
| 1,450 | 17.7 GB | fits, 440 s |
| 2,900 | 59.6 GB | fits, 702 s |
| 4,350 | 78.2 GB | **no structure in 45 min** |

9H9J (3,471 tokens) OOMs: "Tried to allocate 7.91 GiB, 3.82 GiB free". **Practical ceiling
≈3,250 tokens.** No H200 on Jean Zay, so larger targets are permanently out of reach. Memory
rises monotonically across these points — an earlier claim that AMP above 3,840 tokens lowers
memory per token was wrong, based on a mid-run sample.

---

## 3. Traps that have already cost time

1. **`push.sh` runs `rsync --delete` over the mirror.** Anything a job writes *into* the
   checkout is destroyed by the next push. It ate a Slurm log and a finished scoring table
   (38 min of CPU) before `*.out`, `*.err` and `/experiments/*/results/` were excluded. Jobs
   now write to `$SCRATCH/nucleo_runs/modnt_scores/`. **Keep it that way.**
2. **`$SCRATCH` is unset in a non-login shell.** `ssh jz2 'ls $SCRATCH/...'` silently reads
   `/...`. Use `ssh jz2 'bash -lc "..."'` or absolute paths. The mirror is
   `/lustre/fsn1/projects/rech/pyg/uik24wd/nucleo_experiments`, runs are
   `/lustre/fsn1/projects/rech/pyg/uik24wd/nucleo_runs`.
3. **`latest` is a symlink; `find` needs `-L` or `readlink -f`.** Plain `find` on it returns
   nothing and looks like an empty run.
4. **Python buffers in Slurm.** Use `python -u`, or a job that dies at the wall clock leaves
   an empty log and you lose everything it computed.
5. **Stereochecked lDDT REMOVES a residue with out-of-tolerance bonds** rather than
   penalising it — it comes back as exactly `0.000` or vanishes from the per-residue dict. Any
   structure edit that breaks a covalent link therefore scores 0 for reasons unrelated to
   geometry. Always report `--lddt-no-stereochecks` alongside, and gate on equal
   `n_mod_scored` across arms.
6. **`predict_rna.py` catches per-target errors, writes `<dump_dir>/ERR/`, and exits 0.** Job
   success does not mean structures exist. Count the cifs.
7. **CCD codes must be verified through the real loader before a GPU run.** An unknown code
   returns `None` from `get_component_atom_array` and crashes with
   `TypeError: Cannot concatenate 'NoneType' with 'AtomArray'` *after* the model loads. This
   cost 8 jobs via A1IC4, which arrived as a *cofactor*, a path that had no validation.
   `stage1_gates/ccd_in_run_cache.txt` is the verified list (101 codes);
   `scripts/check_run_ccd.py` regenerates it.

---

## 4. The metric, and the shared-atom reference problem

Authority is `benchmark/scoring` (`AGENTS.md`). OST **2.11.1** exactly, env at
`/lustre/fswork/projects/rech/wnk/$USER/conda/envs/nucleo_ost`, exported as `NUCLEO_OST`.
**Not installable on macOS** — osx-arm64 only has 2.12.0, which `tools.py:96` rejects. All
scoring runs on Jean Zay.

Per-residue lDDT comes from `--local-lddt` (not in `OST_FORBIDDEN`). Its output is a **flat**
dict keyed `"CHAIN.RESNUM."` (e.g. `'A.1.': 0.924`) and is keyed on the **model**, not the
reference. That is why modified sites are identified from the declared model's own residue
names and the same keys reused for parent — it avoids mapping author numbering entirely.
Validated: global lDDT from a `--local-lddt` run equals `lddt_ost` to 1e-6; 9SFQ against
itself gives lDDT 1.0 and TM 1.0 exactly.

**The missing-atom artefact.** Both arms are scored against a reference containing the
modification's extra atoms. lDDT is reference-centric, so the parent model — which cannot
have those atoms — is charged for every reference pair involving them. `build_shared_ref.py`
reduces each modified reference residue to the atoms shared with its canonical parent and
writes two variants with identical atoms and coordinates, differing only in naming:
`<ID>.shared_mod.cif` (scores `declared`) and `<ID>.shared_canon.cif` (scores `parent`).

**It is partly broken and this blocks the declared-vs-parent conclusion:**

```
9s1d  works:  parent −0.0511 (raw) → −0.0084 (shared); the declared-parent gap REVERSES
11zj  parent  modified n/a (0.0/2 sites scored)   ← renamed sites not scored at all
9j5p  parent  OST failed ... "Loading data"       ← all 25 structures
```

`shared_mod` works everywhere; only the **renamed** variant misbehaves. The
atom-and-coordinate equality assertion passes, so the defect is not geometry — it is most
likely stale `chem_comp` bookkeeping or an entity/sequence inconsistency introduced by
renaming, which the assertion never checked. Fixing this is thread B's first job.

**Important scope rule:** shared-atom references exist *only* for `declared` vs `parent`,
which differ in atom composition. Any contrast between arms of identical composition (e.g.
`declared` vs a rectified `declared`) must use the **intact** reference, or the endpoint
deletes the very atoms the hypothesis is about.

---

## 5. Targets

Natural-stratum only. References are **biological assembly 1** (`fetch_refs.py`), not the
asymmetric unit — an earlier series used the ASU on both sides and the three worst scores were
exactly the three over-built assemblies.

### First series — scored

| target | RNA nt | mod sites | fold gate |
|---|---|---|---|
| 9S1D | 62 | 3 | PASS 0.51 Å |
| 11ZJ | 33 | 2 | PASS 1.47 Å |
| 9J5P | 89 | 2 | PASS 2.21 Å |
| 13FN | 71 | 1 (T6A) | PASS 2.42 Å |
| 9SFQ | 172 | 16 | FAIL 10.5 Å, `CHAIN_MAP_AMBIGUOUS` |
| 9SDF | 170 | 16 | FAIL 11.9 Å |
| 13FK / 21HP / 21KM | 12 / 8 / 4 | — | EXCLUDED, reference under 20 nt |

9SFQ/9SDF fail because correcting them to 2-protein + 2-RNA homodimers means the model must
place two identical tRNA copies relative to each other, and it does not. **Their `lddt_ost` is
fine (0.79–0.83)** because lDDT is local and tolerant of a wrong inter-copy arrangement, while
a global superposition RMSD is not. The RMSD gate is therefore too harsh for multi-copy
assemblies and should not be applied to them as-is.

### Scale-up — predicted, NOT yet scored

Both arms complete, 25 structures each: **9H8G, 9H9I, 9H9L, 9H9M, 9SDQ, 9XTC, 9XTD, 9XTE**
(456–1,176 nt RNA, 2–11 modified sites each). 9H9N: parent 25/25, declared was at 20/25.
**9H9J: both arms failed, OOM, excluded on hardware grounds.**

Two cautions: 9H8G/9H9I/9H9J/9H9L/9H9M/9H9N are likely one complex in several states, and
9XTC/9XTD/9XTE likewise — they must be clustered before any bootstrap, as 9SFQ/9SDF are.
And the eight scale-up `parent` arms were built under the **permissive ion rule** (up to 33
Mg); 9H9L/9H9N/9H8G were rebuilt under the tightened one (0–2 ions). Within a target both
arms match, so the paired contrast is unaffected, but ion count is a per-target covariate
that differs across the set and is recorded in the build report.

---

## 6. Statistics, honestly

Per-sample sd 0.0249; SE of an arm mean over 25 structures ≈0.0050. **That is not n = 25 for
inference** — it is 5 seeds × 5 samples of one checkpoint on one target. Evidence units nest
residues in targets in 80%-identity clusters. In the first series the effective n is ~4
targets / 3 clusters / 22 modified sites, and **16 of those 22 sites come from 9SFQ alone**,
so any pooled claim is largely a claim about one molecule. The scale-up fixes this; until it
is scored, report per target.

Selection: Nucleo ships a top-N ranked by `ranking_score`, not raw `plddt`
(`runner/dumper.py:247`). Report both all-25 and top-5; `per_residue_sweep.py` writes a
per-structure table so selection is a free aggregation.

Per-residue pLDDT is available from the B-factor column and distinguishes "knows it is
unsure" from "confidently wrong". Measured: 13FN's T6A has pLDDT 39.2 against 75.5 for
canonical residues — the model *does* know. 11ZJ is the opposite, pLDDT +6.97 at sites that
score −0.076.
