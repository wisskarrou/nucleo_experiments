# Modified nucleotides: does Nucleo predict them as well as standard ones?

Status: **Stages 0–1 complete, pilot inputs being built.** Nothing has run on GPU yet.

Code revision for everything below: `0d3e76c+dirty` (the Stage 0/1 tables were produced on the
laptop, env `nucleo_mac`; the revision is recorded here because a result whose revision is unknown
is not a result).

## The question, split

The one-sentence question ("how well does Nucleo do on modified nucleotides?") is three questions.
The reviewer's decomposition, kept here so the write-up cannot drift between them:

| | Question | Answered by this pilot? |
|---|---|---|
| **Q1** | Are modified positions modelled worse than canonical ones in the same chain? | Partly — descriptive only, see *Statistics* |
| **Q2** | Does declaring the CCD code change accuracy against the modified reference? | **Yes. This is the pilot's endpoint.** |
| **Q3** | Does the model miss the *structural consequence* of a modification? | **No.** Needs matched modified/unmodified structures of one construct |

A negative Q2 result is the stronger one: it would say the `modifications` block of the input JSON
is decoration.

## What is already measured (Stages 0–1)

### Where the data is

Training data (`train_pdb`, 5,527 PDB entries released ≤ 2025-06-30) is **not on any machine we
have** and is not publicly released (`docs/data.md` §4). Only the 32 shipped evaluation references
in `benchmark/data/gt*` could be measured directly.

### How much modification there is

| Set | Measured | Result |
|---|---|---|
| Evaluation set (32 shipped references) | residue-level census, all files | 4,915 RNA residues, **1 in-chain modified nucleotide** (CBV, 9G4Q pos. 2). `GTP`×4 and `ANP` are free ligands in their own entity chains |
| Training pool | RCSB proxy, **not a measurement** | 29% of post-cutoff RNA entries carry an in-chain non-canonical residue; the same query over the training window gives a comparable fraction, concentrated in tRNA/rRNA |
| Distillation cells (42% of training draw weight) | by construction | **zero** — designed/natural A/C/G/U with predicted labels |

So the capability is essentially unmeasured by the existing benchmark. Hence a new target set.

### The two coverage gates (`stage1_gates/`)

Run on the laptop, before any GPU time, because both can silently delete the residues under study.

**Gate A, scoring side** — evaluated the way `benchmark/scoring/prep.py` evaluates it: by loading
each real reference with `prep.load(..., is_reference=True)` and reading `Chain.seq`, which is
`one_letter(name)` with a `letter_from_atoms(residue)` fallback (`prep.py:61-62`). Testing the bare
CCD code overstates the failure rate badly — the ring-atom fallback rescues most unmapped names.
Of 154 Stage 0 candidates, **122 clear gate A**; 14 fail to load, 16 lose every modification to the
reference-side O2′ requirement in `prep._is_rna_residue` (which silently deletes 2′-deoxy and
2′-fluoro residues — 17 of 75 codes have no O2′ at all).

**Gate B, input side** — three distinct failure modes, kept separate:

| | Check | Failure | Codes failing (of 75) |
|---|---|---|---|
| B1 | present in the CCD | `_build_polymer_atom_array` raises `AttributeError` on `residue.res_id[:]` (`json_parser.py:293`) | **16 of 75** against the cache actually in use (see *The CCD supplement*) |
| B2 | `get_mol_type` → `rna` | becomes a per-atom ligand token, chain continuity broken | 25 — **including `GTP`, which is `NON-POLYMER`** |
| B3 | canonical `one_letter_code` | `cano_seq_resname` → `N`, MSA column degraded (`parser.py:344-359`) | 34 |

35 of 75 codes clear all three.

### The finding that set the pilot's scope

Natural epitranscriptomic modification (Ψ, m5C, 2′-OMe, m6A, m1A) in the post-cutoff window occurs
in **46 protein–RNA complexes and exactly one RNA-only entry** (9S1D). The RNA-only pool is almost
entirely *synthetic* chemistry — LNA, 2′-F, 4′-methyl, 5-bromo — plus 5′-terminal GTP, which is a
transcription start nucleotide and not a modification at all.

An "RNA-only, templates off" pilot would therefore have measured therapeutic oligonucleotide
chemistry while claiming to measure epitranscriptomics. **Decision: the pilot runs on the natural
stratum, predicted as complexes**, protein chains included, so the reference conformation is the one
the model is asked to produce.

## Design

### Arms

Four arms per target, same checkpoint (`nucleo_post_casp.pt` with its config copy), same seeds, same
MSAs, templates off.

| Arm | Input | Purpose |
|---|---|---|
| `declared` | true modification CCD codes at their positions | the treatment |
| `parent` | each modified position replaced by its canonical parent letter | the counterfactual |
| `sham` | a modification declared at a *canonical* position matched for pairing state and burial; reference unchanged | **the null for re-tokenisation** — without it, `declared − parent` cannot be separated from "re-tokenising a position perturbs the prediction" |
| `memorisation` | `declared`/`parent` on 3–5 *pre-cutoff* targets | the recall ceiling, to calibrate how much of any effect is memorisation |

`declared` and `parent` differ in token count (a modified residue is ~22 tokens, not 1), so the same
seed is **not** a paired observation across arms. Seeds are a variance component; pairing is at
target level only.

### Metrics

- Global `tm` and `lddt_ost` from `benchmark/scoring` — the authority. Both are nearly blind to this
  question (`tm` is C1′-only; a handful of modified residues moves global lDDT well under seed
  noise), so they are a **fold-quality gate, never the endpoint**.
- **Shared-atom per-residue lDDT** for the arm contrast. The reference is stripped to the parent
  atom set and *both* arms are scored against that stripped reference. Scoring the arms against the
  intact reference would hand `declared` a guaranteed win: `parent` has no C7 methyl to match a
  reference C7 methyl, so it loses contacts for *missing atoms* regardless of where it put the ring.
- Modification-own-atom placement reported **only within `declared`**, never as an arm contrast, and
  only on ≤2.2 Å X-ray references with occupancy and B-factor recorded — below that the methyl is
  placed by the depositor's CCD restraints, not by density.
- Chemistry-sensitive local observables the arms share: glycosidic χ, sugar pucker, base-plane RMSD
  after superposition on the two *flanking* residues, DSSR base-pair agreement at the position.
- `model_clashes` / `model_bad_bonds`: covalent geometry errors show up here before lDDT.

Per-residue lDDT does not exist in `benchmark/scoring`. It comes from the same OST binary and the
same `OST_BASE_FLAGS` plus `--local-lddt`, in a wrapper that asserts the global lDDT in that JSON
equals `benchmark/scoring`'s `lddt_ost`. It is a **derived metric** and is labelled as one in every
table (`AGENTS.md` exact-metric rule).

### Relax

Both arms are scored **raw**. `docs/postprocessing.md` §10: a modified residue inside an RNA chain
makes OpenMM fail (`openmm_failed`, no amber14 template). If `parent` relaxed and `declared` did
not, the lDDT difference would be a relax difference.

### Statistics

- Primary statistic: **mean over all samples**, not best-of-5. Best-of-N is biased and its ranker
  (pLDDT) is not comparable across arms with different token counts. Top-1 and best-of-5 reported as
  secondary.
- Per-residue analysis is a **mixed model**, not matched pairs:
  `local_metric ~ is_modified + base_identity + paired + stacked + burial + dist_to_terminus + log(B) + (1|target)`.
  Matched twins are a sensitivity check only. Matching on pairing state and burial alone does not
  control base identity, stacking or terminus distance, and with 1–11 modified residues per target it
  would discard most of the data.
- Bootstrap over **80%-identity clusters of targets**, not over targets: several candidate entries
  are the same construct.
- `n` reported after every filter stage.

### Scale-up decision rule (pre-registered)

Scale up only if all three hold:

1. the `sham` effect is smaller than the smallest effect of interest (0.05 local lDDT / 0.5 Å base RMSD);
2. ≥80% of targets score without `COVERAGE_`/`IDENTITY_BELOW_THRESHOLD` or `openmm_failed`;
3. `n = 2·(1.96+0.84)²·SD²/Δ²` at the observed SD is within the available target pool.

**The pilot cannot produce a negative result.** At ~10 targets it detects roughly 0.08 local lDDT at
80% power; the Ψ literature suggests the true structural effect is smaller than that. "No difference
at n=10" would be an unsupported claim and will not be written.

## Known confounds, carried forward

- **Bound conformation.** The natural stratum is protein-bound. Predicting the complex (not the RNA
  alone) is the mitigation; where a target is a small RNA in a large machine it is excluded.
- **Memorisation.** tRNA and rRNA families are near-duplicated in `train_pdb`, which has no
  redundancy removal. The `memorisation` arm calibrates this; a good result on a tRNA is not
  evidence of generalisation.
- **Eval-window overlap.** The post-cutoff window is exactly the window the released checkpoint was
  selected against. The 60 evaluation ids are excluded; any post-2026-10-01 subset is reported
  separately as the only untouched slice.
- **Templates off** removes a channel that cannot express chemistry anyway (template CSVs are
  C1′-only) but makes global folds worse, so local analysis is gated on local fold correctness.
  Templates-on is the deployed condition and belongs in the scale-up as a second factor.

## Layout

```
stage0_targets/   rcsb_all_meta.json, all_postcutoff_rna.txt, candidates.tsv
stage1_gates/     code_gates.tsv, target_gates.tsv, ccd_defs/, refs/
scripts/          stage0_target_table.py, stage1_gates.py
inputs/           per-target input JSON, one folder per arm
```

## Provenance

- `benchmark/scoring` is the metric authority; every derived metric is labelled.
- `evals/paper_results/` is a reference to verify against, never to overwrite.
- Reviewed before running by `scientific-reviewer`; its findings are applied above and the ones
  deliberately not applied are named in the arm table (Q3 is out of scope for the pilot).

## The CCD supplement

**A claim made earlier in this work was wrong and is corrected here.** It was stated that
5-character "extended" CCD ids are missing from the shipped dictionary as a class. They are not:
the shipped file holds 43,677 components, of which **417 have 5-character ids**.

The real cause is the **snapshot date**. `scripts/fetch_weights.sh` installs
`release_data/ccd_cache/components.v20240608.cif` — a dictionary frozen on **8 June 2024** — and the
supplement that patches newer codes (`supplement_components_20261001.cif`, `configs_data.py:116`)
ships with `scripts/fetch_eval_data.sh`, which was never run here. All 16 codes our candidates need
were released after that date, including `CY5`, which is only 3 characters. Id length is irrelevant.

Verify:

```bash
CCD=release_data/ccd_cache/components.v20240608.cif
grep -c '^data_' "$CCD"                    # 43677
grep -cE '^data_[A-Z0-9]{5}$' "$CCD"       #   417
grep -q '^data_CY5$' "$CCD" && echo in || echo absent   # absent (released 2026-02-18)
```

### What was built

A supplement assembled from the **official wwPDB definitions** of the 16 codes, not from
`scripts/gen_custom_ccd.py`. That script is for invented ligand codes: it rejects any code failing
`^[a-z][a-z0-9]{2}$` (`gen_custom_ccd.py:53`, enforced at line 116), which excludes every real code
here, and it generates geometry from SMILES with an RDKit conformer. The official definitions give
real ideal coordinates, the correct `_chem_comp.type` (so `get_mol_type` returns `rna`, not
`ligand`) and correct leaving-atom flags. `ccd.py:72-85` merges any block whose code the main CCD
lacks and refuses to shadow one it has, so no format restriction applies there.

Built by `scripts/build_ccd_supplement.py`, deployed to
`$NUCLEO_DATA_ROOT/ccd_cache/`, pickle built with `gen_ccd_cache.precompute_ccd_mol` (the loader
needs **both** files: `ccd.py:62`). Verified through the real loader:

```
custom CCD extension: added ['A1CAK','A1CAL',...,'CY5']   custom CCD enabled: True
A1I9V  build=22 atoms  mol_type=rna  one_letter=U
A1CU1  build=24 atoms  mol_type=rna  one_letter=A
```

Two recorded interventions, neither of which invents chemistry:

1. `--parent-to-one-letter`: four codes carried `one_letter_code = '?'` but did record a parent in
   `mon_nstd_parent_comp_id`. Since `get_one_letter_code` reads only the former, wwPDB's own parent
   was copied across (`A1CAK→G, A1CAL→U, A1CAM→U, A1CU1→A`), logged to
   `stage1_gates/supplement_patched_one_letter.txt`.
2. Ring-atom fallback in `build_inputs.py`: for codes where wwPDB records no parent at all, the
   parent is inferred from the base ring atoms using the **same rule the scorer applies on the
   reference side** (`prep.letter_from_atoms`, `prep.py:85-103`). So input and reference agree on
   the parent by construction. Resolves `A1L3P→U` (5-carboxymethylaminomethyluridine, a real tRNA
   modification typed `non-polymer` by wwPDB), `A1CNL→A`, `A1CNM→U`, `A1CNT→U`.

Six codes remain `non-polymer` by wwPDB annotation and so are still ligand tokens; that is not
edited.

### What it recovered

Candidate pool **77 → 84**, and `A1I9V` restored to 9SFQ as a declared modification instead of a
parent substitution. It recovered **none** of the fold-gate failures, which were never a CCD
problem.

## Target funnel

| step | n | what removes targets |
|---|---|---|
| clear both gates, ≥1 usable modification | 84 | (77 before the supplement) |
| natural stratum | 47 | scope choice; the rest is synthetic chemistry |
| total tokens ≤ 2048, **protein counted** | 14 | ribosomes and spliceosomes, median 4,728 tokens |
| ≥20 reference residues and ≥1 modification survive loading | 8 | 6-nt RNAs; 2′-F constructs whose reference evaporates under the O2′ rule |
| fold gate (tm) | 5 + 1 marginal | MSA-free complexes misfolded |

The binding constraints are **protein size** and **the MSA**, not the dictionary.

## Correction: the sham arm was mis-constructed

As first written, sham positions were chosen using burial and pairing computed from **each
reference's coordinates**. That makes the null arm a function of the reference rather than of the
sequence, and it showed: 9SFQ and 9SDF (same tRNA, 1 nt apart, identical protein) drew sham sites up
to 8 residues apart and their sham tm diverged by **0.10**, while their declared and parent arms
agreed to **0.0006**. The null was carrying variance from the placement procedure, not the model.

Fixed: sham placement is now a deterministic function of the sequence — same parent base, nearest
eligible position, no structural input. After the fix the twins differ at exactly one sham site, and
that difference is *caused by their one real sequence difference* (position 16 is C in 9SFQ and U in
9SDF; 4SU's parent is U, so position 16 is eligible only in 9SDF). Recorded trade-off: a sham site
may sit in a different structural context than the modification it mimics. That is acceptable
because the arm measures the cost of re-tokenisation, which must be comparable wherever the
sequence is.

**The sham results already collected are therefore void** and are re-run.

## Protein MSAs

Feasible offline on Jean Zay, which removes the condition that cost three targets.

- Databases: `/lustre/fsmisc/dataset/ColabFold/230517` (`uniref30_2302_db`, 228 GB index;
  `colabfold_envdb_202108_db`; `pdb100`), marked `COLABDB_READY`; plus the AlphaFold stacks
  (`uniref90`, `mgnify`, `bfd`, `uniprot`) under `/lustre/fsmisc/dataset/AlphaFold-2.3.1`.
- Tool: `colabfold_search` at
  `/lustre/fshomisc/sup/hpe/pub/miniforge/26.1.1-3/envs/colabfold-1.6.3-v100/bin`.
- **Not** `scripts/msa/protein_msa_one.sh`, which posts sequences to `api.colabfold.com`: compute
  nodes have no network, and the database is local, so nothing leaves the site.
- Job: `scripts/protein_msa.slurm`, partition `prepost` (3 TB RAM — `uniref30_2302_db.idx` alone is
  228 GB; a 191 GB `cpu_p1` node would thrash). There is no CPU account on this project, so it is
  billed to `wnk@v100`.
- Covers the 7 unique protein sequences of the 8-target pool. RNA chains stay sequence-only: no
  rMSA pipeline is available for new targets.

Runs with and without protein MSAs are **different conditions and must not be pooled**.
