# Thread B — scoring parent vs declared, and modified vs standard

Read `CONTEXT.md` first. This file is the task.

**The headline is already earned and should be written up: modified nucleotides score below
canonical ones in every target and both arms. Everything else here is making that claim
precise and establishing whether the `declared − parent` difference is real or an artefact.**

---

## 1. Two different questions, kept apart

| | question | contrast | reference to use |
|---|---|---|---|
| **Q1** | does Nucleo build modified residues as well as canonical ones? | within an arm: modified sites vs canonical sites | intact deposited |
| **Q2** | does *declaring* the modification help? | between arms at the same positions | **shared-atom** (arms differ in atom composition) |

Q1 is the question the project set out to answer and is the better-powered one — it is paired
within a structure, so it carries none of the between-target variance that leaves Q2 at n ≈ 4.
Q2's confound is positional and uncontrolled; Q1's control is the parent arm at the *same*
positions, which is what makes the parent arm worth having.

Report them as **two experiments**, per target and per residue. Do not merge them into one
three-level table with a single Δ column.

---

## 2. Tooling

| script | does |
|---|---|
| `scripts/per_residue_sweep.py` | the main instrument: per-residue lDDT at modified vs canonical sites, per-structure table with `plddt`/`ranking_score`/`gpde`, pLDDT calibration, top-5 vs all-25 selection |
| `scripts/build_shared_ref.py` | shared-atom references for Q2 |
| `scripts/score_sweep.py` | whole-`ScoreRecord` sweep (tm, lddt_ost, rmsd_c1p, flags, provenance) |
| `scripts/validate_ost.py` | OST environment and determinism checks |
| `scripts/per_residue.slurm` | runs all of the above; modes via `--export=ALL,PERARM=,SHARED_REFS=,ORACLE=,TARGETS=` |

Launch pattern that starts immediately (see `CONTEXT.md` §2 for why):

```bash
bash scripts/jz/push.sh
ssh jz2 'bash -lc "cd \$SCRATCH/nucleo_experiments && sbatch \
  --export=ALL,PERARM=25,TARGETS=\"9s1d 11zj 9j5p 13fn 9sfq 9sdf\" \
  experiments/modified_nt/scripts/per_residue.slurm"'
```

Modified sites are identified from the **declared model's own residue names**, restricted to
RNA polymer chains (`check_polymer_type() == PolymerType.Rna`), and the same `(chain, resnum)`
keys are reused for parent. Keep that: it avoids author-numbering mapping, and the chain
restriction is what stopped sinefungin — a ligand in 9J5P's chain D — being counted as a
modified nucleotide.

---

## 3. Job one: fix the shared-atom references

Q2 is blocked on this. Symptoms, all on the **renamed** variant only:

```
11zj  parent    modified n/a (0.0/2 sites scored)
9j5p  parent    OST failed ... "Loading data"   (all 25 structures)
9s1d  works:    parent −0.0511 (raw) → −0.0084 (shared)
```

`build_shared_ref.py` writes two variants with identical atoms and coordinates differing only
in residue naming, and asserts that equality — which passes. So the defect is not geometry. It
is most likely stale `chem_comp`/entity bookkeeping left by renaming a residue, which the
assertion never checked. Add a validity check that the written file actually **loads and
scores**, not merely that its atoms match.

**Why it matters:** at the one target where it works, the declared-vs-parent gap at modified
sites *reverses* (declared −0.0317 vs parent −0.0084). If that holds across targets, the
"declaring the modification helps" effect is the missing-atom artefact and should be retracted
rather than reported. On the raw reference the per-target effects already have opposite signs
(9S1D +0.029, 9J5P −0.009, 9SFQ −0.044), which is the signature of a mechanical confound
rather than chemistry — a real chemical effect would share a sign.

---

## 4. Job two: score the scale-up

Eight targets have both arms complete at 25 structures each and **have never been scored**:
9H8G, 9H9I, 9H9L, 9H9M, 9SDQ, 9XTC, 9XTD, 9XTE — plus 9H9N once its declared arm finishes.
456–1,176 nt of RNA and 2–11 modified sites each.

This is the single highest-value action in this thread. It takes the per-residue table from
4 targets / 22 sites — 16 of them from 9SFQ alone — to roughly 12 targets, which is what makes
any pooled statement defensible. Cluster 9H8G/9H9I/9H9L/9H9M/9H9N as one unit and
9XTC/9XTD/9XTE as another before any bootstrap.

---

## 5. Job three: the per-residue endpoint, properly

1. **Both lDDT channels, always.** Stereochecked lDDT *removes* a residue with bad bonds
   rather than penalising it; report `--lddt-no-stereochecks` beside it and gate on equal
   `n_mod_scored` across arms, or means are taken over different residue sets.
2. **Address the positional confound.** The raw modified-vs-canonical comparison is confounded
   because modifications sit in conserved, often buried, flexible sites. Options: match
   canonical comparators on burial and pairing state, or compare within the same loop. State
   plainly that it is unaddressed if you do not do it.
3. **Chemistry-sensitive observables** that a global metric cannot see and that both arms
   share: glycosidic χ, sugar pucker, base-plane RMSD after superposition on flanking
   residues, own-atom RMSD. Global `tm` is C1′-only and cannot see a methyl — keep it out of
   any modification claim.
4. **Resolution stratification.** At 3 Å and worse the deposited modification conformation is
   restraint-driven, so reference and prediction may agree for reasons of shared refinement
   dictionaries. Record resolution and method per reference.
5. **The 9SFQ/9SDF fold gate.** They fail on all-copy C1′ RMSD (10.5 / 11.9 Å) because the
   model misplaces two identical tRNA copies relative to each other, while their `lddt_ost` is
   healthy at 0.79–0.83. lDDT is local and tolerant of that; a global superposition is not.
   **Do not exclude them on the RMSD gate** — fix the gate for multi-copy assemblies instead,
   or report per-copy.

---

## 6. What is already known, so it is not re-measured

- Per-residue pLDDT (B-factor column, scale auto-detected) answers "does the model know?":
  13FN's T6A has pLDDT 39.2 vs 75.5 canonical — it knows. 11ZJ is **confidently wrong**:
  pLDDT +6.97 at sites scoring −0.076. This is a reportable finding about confidence
  calibration at modified sites.
- Nucleo ranks its shipped top-N by `ranking_score`, not raw `plddt` (`runner/dumper.py:247`).
  Report all-25 and top-5 side by side; divergence between them is itself a calibration
  finding. Note that pLDDT does not update if coordinates are edited.
- 25 structures per arm were verified not to change the 5-structure values materially, but the
  first 5 by sorted path are **all seed 101** — any future subsampling must span seeds.
- All 75 modification codes plus every cofactor and ion referenced by the inputs build through
  the real loader (101 verified codes in `stage1_gates/ccd_in_run_cache.txt`). No parent
  substitutions were needed.

---

## 7. Known limitations to carry into any write-up

1. Published lDDT in `evals/paper_results/` cannot be reproduced — the predicted structures do
   not ship. Verified impossible, not skipped.
2. Overlap with the 33 internal evaluation targets is unverifiable: `eval_internal_ids.txt`
   holds codenames and the `deposit` column is empty for all 33 rows. Only the 27 external
   targets are excludable.
3. RNA MSAs were unavailable; protein MSAs were built (7 `.a3m`, 10,839 sequences in the
   first) and are hash-keyed to the inputs.
4. No prior benchmark of AF3-class models on modified nucleotides was found — one NAR
   benchmark explicitly excluded heavily modified residues. The Q1 result is novel and stands
   on its own; do not fold it into a tool evaluation.
5. `README.md`'s own rule applies: the pilot cannot produce a negative result. State the
   smallest effect of interest (0.05 per-residue lDDT was used) and judge against it.

---

## 8. Order of work

1. Fix and validate the shared-atom references (§3) — unblocks Q2.
2. Score the eight scale-up targets, both arms, 25 structures (§4) — unblocks every pooled
   claim.
3. Re-run the first series with both lDDT channels and the equal-`n_scored` gate.
4. Write up Q1 per target and per residue, with the positional confound stated. Check the
   numbers against the claims before publishing anything.
