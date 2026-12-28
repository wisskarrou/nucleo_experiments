# Modified nucleotides

Nucleo accepts modified nucleotides — pseudouridine, 2′-O-methylation, the hypermodified
nucleosides of the tRNA anticodon loop — through the `modifications` block of its input JSON. Its
published evaluation says nothing about how well it places them: across the 32 reference
structures shipped in `benchmark/data/`, 4,910 RNA residues carry **one** non-canonical residue,
and that one is a brominated cytidine used for crystallographic phasing.

**So this directory folds some.** Ten post-cutoff PDB entries that do carry modified residues,
each in four configurations, scored per residue. It is a small exploratory set: the numbers it
yields are trends worth knowing about, not a powered study, and `RESULTS.md` says where each of
them is thin.

**What came out: [`RESULTS.md`](RESULTS.md).** This file covers the design, the target selection
and how to reproduce the runs.

## Where the predicted structures are

All 1,000 of them are committed in this repository, under
[`structures/`](structures/) — nothing needs to be downloaded or re-run to look at them or build
on them:

```
experiments/modified_nt/structures/<target>/<arm>/      MSA-free series       (secondary)
experiments/modified_nt/structures/<target>/<arm>_msa/  protein MSA + rMSA    (primary)
```

`<target>` is one of `9s1d 9j5p 13fn 13fk 11zj 9sfq 9sdf 9sdq 21hp 21km` and `<arm>` is `declared`
or `parent`; each directory holds 25 gzipped mmCIF files, 5 seeds × 5 samples.

```bash
# look at one model
gunzip -c experiments/modified_nt/structures/9sfq/declared_msa/9sfq_declared_msa_seed_101_sample_0.cif.gz | less

# open the primary-condition declared models of one target in ChimeraX
open experiments/modified_nt/structures/13fn/declared_msa/*.cif.gz
```

These are **raw model output** — no relax, no pLDDT restore, no 5′-phosphate repair — so they are
the exact files the scorer read. The B-factor column carries pLDDT. Every row of
`results/scores_cmp_<target>.tsv` names one of them; its `condition` column says which of the two
directories to look in. Per-run code revision, input hash and reproducibility flag are in
`structures/MANIFEST.tsv`, and `structures/README.md` explains the layout in full.

## What was run

Each target is folded in **four configurations**, the crossing of two deliberate variables, with
5 seeds × `N_sample` 5 = 25 structures in each:

| | `declared` arm | `parent` arm |
|---|---|---|
| **protein MSA + RNA rMSA** | true sequence, modified residues named as themselves | same sequence, each modified residue replaced by its canonical parent |
| **no MSA** | " | " |

10 targets × 2 arms × 2 conditions × 25 = **1,000 predictions**, all committed above.

## The questions they answer

| | Question | From | Status |
|---|---|---|---|
| **Q1** | Are modified positions built less accurately than canonical positions in the same chain? | modified vs canonical residues *within* an arm | 7 paired targets, plus 9J5P unpaired |
| **Q2** | Does declaring the CCD code change accuracy against the modified reference, compared with giving the model the canonical parent? | `declared` vs `parent` | 6 targets |
| **—** | How much of either answer depends on having alignments? | the two MSA conditions, never pooled | 10 targets |
| **Q3** | Does the model miss the *structural consequence* of a modification? | — | Out of scope: needs matched modified/unmodified structures of one construct |

Q2 is the question with consequences for users: a null result would say the `modifications` block
changes little in the output.

**This is a pilot, and the sample is the binding limitation.** At ~10 targets the design detects
roughly 0.08 per-residue lDDT at 80 % power, against a smallest-effect-of-interest fixed in
advance at 0.05. It can show an effect of that size; it cannot establish the absence of one.
Several targets carry a single modified residue, and the two tRNA–synthetase entries that supply a
third of all scored sites are the same system 1 nt apart. `RESULTS.md` reports per target and
flags every place a summary rests on one of them.

## Design

### Arms

The two arms differ only in how each modified position is named (`PSU`, `2MG`, `T6A`, … against
the canonical parent base); everything else — checkpoint, seeds, conditions — is held fixed.

A modified residue is ~22 tokens, not 1, so the two arms differ in token count and a seed is
**not** a paired observation across arms. Seeds are a variance component; pairing is at target
level.

### Conditions

| | |
|---|---|
| checkpoint | `nucleo_post_casp`, the single released checkpoint |
| sampling | 5 seeds × `N_sample` 5 = 25 structures per arm |
| MSA | **protein MSA + RNA rMSA on every chain**, uniformly across arms and targets. An MSA-free series over the same targets, arms and seeds is reported as a secondary condition |
| templates | off — template CSVs are C1′-only, so the channel cannot express chemistry, and a homologous template would silently carry the modification's structural consequence |
| relax | none; raw coordinates are scored |
| reference | biological assembly 1 of the deposited entry, never the asymmetric unit |
| scoring | OpenStructure 2.11.1 through `benchmark/scoring` |

Relax is omitted deliberately: a modified residue inside an RNA chain has no amber14 template, so
OpenMM fails on the `declared` arm (`docs/postprocessing.md` §10). If `parent` relaxed and
`declared` did not, an lDDT difference between the arms would partly be a relax difference.

Templates-on is the deployed configuration and is **not** what is measured here. The two MSA
conditions are likewise different conditions: they are reported side by side and must not be
pooled.

**The RNA alignments are rMSA over RNAcentral and Rfam, built for this experiment; NCBI `nt` was
not staged.** They are therefore shallower than the alignments the released checkpoint was trained
on, and absolute accuracy here is a lower bound on what the full training-time stack would give.
Depth is recorded per chain by each prediction job (`latest/msa_depths.txt`, reproducible with
`scripts/msa_depth_report.py`): 34 chains, none without an alignment file, 5 query-only. The
MSA-free series that preceded this one is kept as the secondary condition rather than discarded.

### Metrics

Every number in the results comes from `benchmark/scoring`, the repository's scoring authority. No
proxy metric appears in a conclusion.

- **Per-residue lDDT** — the endpoint. Derived from the same OST binary and the same
  `OST_BASE_FLAGS` with `--local-lddt` added, in a wrapper that asserts the global lDDT of that run
  equals `benchmark/scoring`'s `lddt_ost` for the same pair. It is labelled a derived metric wherever
  it appears.
- **Within-residue reconstruction** — per-*atom* lDDT over a residue's own atoms, restricted to
  atoms scored in both arms. A residue can be well built and badly placed, or the reverse, so both
  measures are reported.
- **Global `tm` and `lddt_ost`** — a fold-quality gate, never the endpoint. `tm` is C1′-only, and a
  handful of modified residues moves global lDDT well below seed noise.
- `model_clashes` / `model_bad_bonds` — covalent geometry errors surface here before they reach lDDT.

### Shared-atom references

Q2 cannot be read against the deposited reference. lDDT is reference-centric, so the `parent` arm —
which by construction has no C7 methyl, no threonylcarbamoyl arm — is charged for every reference
pair involving atoms it was never given, and would lose regardless of where it put the ring.

`scripts/build_shared_ref.py` reduces each modified reference residue to the atoms it shares with
its canonical parent and writes two variants, identical in atoms and coordinates and differing only
in naming: `<ID>.shared_mod.cif` scores `declared`, `<ID>.shared_canon.cif` scores `parent`. Each
arm is scored against the variant whose naming matches its own, over the same atom set.

Two consequences, both enforced in code:

- **Stereochecks are off for Q2.** Stereochecked lDDT judges a residue against the dictionary of
  whatever it is *named* and *removes* an out-of-tolerance residue rather than penalising it. The
  arms name the same residue differently by construction, so a cross-arm comparison on that channel
  would use two dictionaries; the scoring code refuses to combine shared-atom references with it.
- **Shared-atom references are for `declared` vs `parent` only.** Any contrast between arms of
  identical atom composition must use the intact reference, or the endpoint deletes the atoms the
  hypothesis is about. Q1 is measured on the intact reference for exactly this reason.

### Statistics

- Primary statistic is the **mean over all 25 samples**, not best-of-5: best-of-N is biased, and its
  ranker is not comparable across arms with different token counts. Top-1 and best-of-5 are
  secondary.
- The 25 structures of an arm are 5 seeds × 5 samples of one checkpoint on one target — a variance
  estimate, **not** n = 25 for inference. Evidence units nest residues in targets in 80 %-identity
  clusters, so a bootstrap resamples clusters, not targets: several candidate entries are the same
  construct.
- Per-residue analysis is specified as a mixed model,
  `local_metric ~ is_modified + base_identity + paired + stacked + burial + dist_to_terminus + log(B) + (1|target)`.
  Matched twins are a sensitivity check only: matching on pairing state and burial does not control
  base identity, stacking or terminus distance, and with 1–11 modified residues per target it
  discards most of the data.
- `n` is reported after every filter stage, and realised sample size is recorded rather than assumed.

## Choosing targets

Candidates are PDB entries released after the training cutoff, carrying enough modified residues to
support per-residue statistics rather than a single anecdote.

### The natural stratum

Natural epitranscriptomic modification (Ψ, m5C, 2′-OMe, m6A, m1A) in the post-cutoff window occurs
in 46 protein–RNA complexes and exactly one RNA-only entry. The RNA-only pool is almost entirely
*synthetic* chemistry — LNA, 2′-F, 4′-methyl, 5-bromo — plus 5′-terminal GTP, a transcription start
nucleotide rather than a modification.

An RNA-only pilot would therefore have measured therapeutic oligonucleotide chemistry while claiming
to measure epitranscriptomics. **The study runs on the natural stratum, predicted as complexes**,
protein chains included, so the reference conformation is the one the model is asked to produce.
`scripts/classify_codes.py` encodes the natural / terminal / synthetic split as a rule with a reason
per code, so it can be re-applied to a larger pool and checked; borderline calls are flagged rather
than silently placed in a stratum.

### Coverage and input gates

Two classes of gate run before any GPU time, because both can silently delete the residues under
study.

**Scoring side.** Each reference is loaded the way `benchmark/scoring/prep.py` loads it and
`Chain.seq` is read, which is `one_letter(name)` with a `letter_from_atoms(residue)` fallback.
Testing the bare CCD code overstates the failure rate — the ring-atom fallback rescues most unmapped
names. Of 154 candidates, 122 clear this gate; 14 fail to load, and 16 lose every modification to the
reference-side O2′ requirement in `prep._is_rna_residue`, which drops 2′-deoxy and 2′-fluoro residues
(17 of 75 codes have no O2′ at all).

**Input side**, three distinct failure modes kept separate:

| | Check | Failure mode | Codes failing (of 75) |
|---|---|---|---|
| B1 | present in the CCD cache the run will load | `_build_polymer_atom_array` raises `AttributeError` on `residue.res_id[:]` | 16 |
| B2 | `get_mol_type` → `rna` | becomes a per-atom ligand token, chain continuity broken | 25 — including `GTP`, which is `NON-POLYMER` |
| B3 | canonical `one_letter_code` | `cano_seq_resname` → `N`, MSA column degraded | 34 |

35 of 75 codes clear all three. B1 must be checked **through the real loader on the machine that
runs the prediction** (`scripts/check_run_ccd.py`): an unknown code returns `None` from
`get_component_atom_array` and crashes only after the model has loaded.

**Reference coverage.** Having a deposited structure is not the same as having a deposited structure
*of what is predicted*. Input is built from the entry's SEQRES, and some depositors list a
full-length sequence while modelling one domain of it — masked cryo-EM reconstructions of the 30S
head and body are the sharp case. `scripts/reference_coverage_gate.py` measures, per RNA chain,
coverage against the input sequence, the longest internal gap and each terminal truncation. A target
passes at coverage ≥ 0.90, **or** if everything missing is short (no internal gap and no terminal
truncation over 20 nt). Coverage alone would not separate an ordinary frayed 3′ end from a missing
455-residue domain: both score near 0.7.

### Funnel

| Step | n | What it removes |
|---|---|---|
| clear the code and scoring gates, ≥1 usable modification | 84 | |
| natural stratum | 47 | synthetic chemistry — a different study |
| fits the measured token budget | 14 | ribosomes and spliceosomes, median 4,728 tokens |
| ≥20 reference residues and ≥1 modification survive loading | 8 | 6-nt RNAs; 2′-F constructs whose reference evaporates under the O2′ rule |
| fold gate | 6 + 1 marginal | two 8-mers: one whose lDDT is 0.32, one with 4 modelled reference residues |

The coverage gate applies to every candidate and bites hardest on the larger entries added later: of
the nine ribosomal entries that pass the earlier gates, all nine are masked domain reconstructions
and are excluded, and they are two particles rather than nine independent targets.

The binding constraints are **protein size** and **the MSA**, not the chemical dictionary. The
token budget comes from measurement, not assumption: peak GPU memory was sampled against token count
while real predictions ran, giving a practical ceiling near 3,250 tokens on an 80 GB card, above
which targets OOM or fail to produce a structure within the wall clock.

## CCD coverage

Most modification codes needed here are absent from the shipped dictionary, and the reason is the
**snapshot date**, not the id format. `scripts/fetch_weights.sh` installs
`release_data/ccd_cache/components.v20240608.cif`, frozen on 8 June 2024 — 43,677 components, of
which 417 already have 5-character ids. The supplement that patches newer codes ships with
`scripts/fetch_eval_data.sh`. Every code this study needs was released after that date, including
the 3-character `CY5`:

```bash
CCD=release_data/ccd_cache/components.v20240608.cif
grep -c '^data_' "$CCD"                    # 43677
grep -cE '^data_[A-Z0-9]{5}$' "$CCD"       #   417
grep -q '^data_CY5$' "$CCD" && echo in || echo absent   # absent
```

`scripts/build_ccd_supplement.py` assembles a supplement from the **official wwPDB definitions** of
the missing codes. Not from `scripts/gen_custom_ccd.py`, which exists for invented ligand codes: it
rejects any code failing `^[a-z][a-z0-9]{2}$`, which excludes every real code here, and generates
geometry from SMILES with an RDKit conformer. The official definitions give real ideal coordinates,
the correct `_chem_comp.type` — so `get_mol_type` returns `rna` rather than `ligand` — and correct
leaving-atom flags. `ccd.py` merges any block whose code the main CCD lacks and refuses to shadow one
it has, so no format restriction applies to the merge.

The loader needs **both** the `.cif` and a matching `.rdkit_mol.pkl`; a `.cif` alone is silently
ignored. The pickle is built where the prediction runs, with `gen_ccd_cache.precompute_ccd_mol`.

Two interventions are applied and logged, neither of which invents chemistry:

1. `--parent-to-one-letter`: four codes carry `one_letter_code = '?'` but do record a parent in
   `mon_nstd_parent_comp_id`. Since `get_one_letter_code` reads only the former, wwPDB's own parent
   is copied across; the changes are listed in `stage1_gates/supplement_patched_one_letter.txt`.
2. Ring-atom fallback in `build_inputs.py`: where wwPDB records no parent at all, the parent is
   inferred from the base ring atoms using the **same rule the scorer applies on the reference
   side** (`prep.letter_from_atoms`), so input and reference agree by construction.

Codes that remain `non-polymer` by wwPDB annotation are still ligand tokens; that annotation is not
edited. One consequence is visible in the results: a residue typed non-polymer is not scored inside
the polymer under its own name, but is once renamed to its parent, which makes that site unpairable
between arms.

## Reproducing

Prediction and scoring need GPUs and OpenStructure; the Slurm job templates under `scripts/` carry
the submit lines. Scheduler accounts, partitions and module names are site-specific — adjust them
before use. Everything else runs on a workstation.

```bash
# 1. candidate table and gates
python scripts/stage0_target_table.py
python scripts/stage1_gates.py
python scripts/classify_codes.py

# 2. references, as biological assembly 1
python scripts/fetch_refs.py --targets 9S1D 11ZJ 9J5P 13FN 9SFQ 9SDF 9SDQ

# 3. CCD: which codes the run can actually build, then the supplement for the rest
#    (step 3a runs on the machine that will run the prediction)
python scripts/check_run_ccd.py --codes-from stage1_gates/code_gates.tsv \
    --out stage1_gates/ccd_in_run_cache.txt
python scripts/build_ccd_supplement.py --parent-to-one-letter

# 4. inputs, one folder per target with one JSON per arm
python scripts/build_inputs.py --targets 9s1d 11zj 9j5p 13fn 9sfq 9sdf 9sdq
python scripts/reference_coverage_gate.py --targets 9S1D ... --out stage1_gates/reference_coverage.tsv

# 5. alignments (primary condition). The RNA database is built once and reused.
sbatch scripts/rmsa_db_fetch.slurm                  # RNAcentral + Rfam, ~13 GB download
sbatch scripts/rmsa_db_build.slurm                  # makeblastdb + cmpress; needs the fetch
sbatch scripts/protein_msa.slurm                    # ColabFold/MMseqs2, one a3m per protein chain
QUERY=experiments/modified_nt/inputs/proteins_9sdq.fasta sbatch scripts/protein_msa.slurm
python scripts/build_rna_queries.py                 # unique RNA queries, keyed by sequence hash
sbatch scripts/rmsa_one.slurm rna_<hash>            # one job per unique RNA query
python scripts/msa_depth_report.py --rna-msa-dir <dir> --protein-msa-dir <dir>

# 6. inputs for the primary condition, with unpairedMsaPath on every RNA and protein chain
python scripts/build_msa_inputs.py --targets 9s1d 11zj 9j5p 13fn 13fk 9sfq 9sdf 9sdq 21hp 21km

# 7. predict: one job per target per arm. MSA=1 selects inputs_msa/ and substitutes the
#    alignment directories; the job refuses to start if a placeholder survives or an a3m
#    does not match its chain sequence.
MSA=1 sbatch scripts/predict_arm.slurm 9s1d declared     # primary condition
MSA=1 sbatch scripts/predict_arm.slurm 9s1d parent
sbatch scripts/predict_arm.slurm 9s1d declared           # secondary, MSA-free

# 8. fold gate, then the per-residue endpoints. CONDITION picks the series to read;
#    omitting it reads the MSA-free runs, so pass it explicitly for the primary condition.
sbatch scripts/score.slurm sweep                                        # both conditions, side by side
CONDITION=msa SHARED_REF=1 SHARED_REFS=<dir> NOSTEREO=1 PERARM=25 \
    sbatch scripts/per_residue.slurm                                    # Q2
CONDITION=msa PERARM=25 sbatch scripts/per_residue.slurm                # Q1
CONDITION=msa PERARM=25 sbatch scripts/shared_atom_quality.slurm
```

Four references carry a component OpenStructure's compound library knows but gives no one-letter
code, and OST refuses to load them over its own inconsistency about it.
`scripts/ost_seqres_patch.py` writes copies it will load, with a control that the fallback grouping
changes no number; `SEQRES_PATCH=1` runs it from the scoring job.

Jobs write outputs outside the repository checkout: `scripts/jz/push.sh` mirrors the checkout with
`rsync --delete`, so anything a job writes into it is destroyed by the next push.
`scripts/jz/pull.sh` brings a run back; it passes `--copy-unsafe-links` so the ranked
`top_5_by_plddt` entries, which are absolute symlinks on the cluster, arrive as real files rather
than dangling links. Both series' structures were copied back afterwards and are committed under
`structures/`, with the per-run code revision and input hash in `structures/MANIFEST.tsv`.

## Layout

```
stage0_targets/   candidate table from the post-cutoff RCSB query
stage1_gates/     code and coverage gates, per-code CCD definitions, the supplement, references
inputs/           per-target input JSON, one file per arm, with a build report (MSA-free)
inputs_msa/       the same inputs with unpairedMsaPath on every RNA and protein chain (primary)
scripts/          selection, alignments, input building, scoring and analysis; Slurm job templates
results/          every table in RESULTS.md, with its per-structure companion; *_msa.tsv is the
                  primary condition, the unsuffixed files the MSA-free one
structures/       all 1,000 predicted structures, gzipped mmCIF, with a provenance manifest:
                  <target>/<arm>/ is the MSA-free series, <target>/<arm>_msa/ the primary one
RESULTS.md        the write-up
```

## Confounds and limits

Carried in the results and restated at every claim:

- **Position.** Modifications sit at functionally special places — anticodon loop, catalytic core —
  which may be harder to predict for reasons unrelated to chemistry. The `parent` arm is the control:
  it is scored at the same positions with plain A/C/G/U. This turns out to be the dominant effect.
- **Memorisation.** tRNA and rRNA families are near-duplicated in `train_pdb`, which has no
  redundancy removal, and most targets here are tRNA or rRNA. A good result on a tRNA is not evidence
  of generalisation. The pre-registered `memorisation` arm — the same contrast on pre-cutoff targets,
  to calibrate the recall ceiling — was not run.
- **Evaluation-window overlap.** The post-cutoff window is the window the released checkpoint was
  selected against. The 60 evaluation ids are excluded.
- **Bound conformation.** The natural stratum is protein-bound; predicting the complex rather than
  the RNA alone is the mitigation, and a small RNA inside a large machine is excluded.
- **Evidence units.** Two of the targets are the same tRNA–synthetase system one nucleotide apart,
  and their sites are positions × copies, not independent observations.

Not measured: the modification's own atoms (both Q2 measures are restricted to atoms the parent also
has), templates-on, and the pre-registered secondary endpoints — base RMSD after superposition on the
flanking residues, glycosidic χ, sugar pucker and DSSR base-pair agreement.

## Conventions

- A result whose code revision is unknown is not a result: every job records the pushed revision, the
  input hash and the CCD actually in force alongside its outputs.
- `benchmark/scoring` is the metric authority; every derived metric is labelled as one.
- `evals/paper_results/` is a reference to verify against, never to overwrite.
- Every shared-atom reference is self-scored before use: it must load, return lDDT exactly 1.0, and
  cover the same residue set on both channels.
- Contrasts are verified paired by comparing the scored residue *sets*, not their counts, which a
  compensating swap would satisfy. A target whose arms disagree is excluded from summaries.
