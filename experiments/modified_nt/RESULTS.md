# Modified nucleotides in Nucleo

RNA is chemically modified in the cell — pseudouridine, 2′-O-methylation, the hypermodified
nucleosides of the tRNA anticodon loop. Nucleo accepts these residues as input, but they are
effectively absent from the evaluation set it ships with, so nothing published about the model
says how it treats them.

**So we folded some.** Ten post-cutoff PDB entries that do carry modified residues, predicted in
four configurations each, and scored per residue. This directory is the record of those runs: the
structures, the numbers taken from them, and the scripts that produced both.

**It is a small set, and the numbers below are trends rather than findings.** Six to eight targets
support per-target statistics, several carry a single modified residue, and two tRNA–synthetase
entries that behave almost identically contribute a third of all scored sites. Confidence
intervals are wide and some of them are dominated by one target; where that happens it is said so.
Nothing here is powered to establish the absence of an effect.

---

## Where the predicted structures are

All 1,000 are committed in this repository, under [`structures/`](structures/) — nothing needs to
be downloaded or re-run to look at them or build on them:

```
experiments/modified_nt/structures/<target>/<arm>/      MSA-free
experiments/modified_nt/structures/<target>/<arm>_msa/  protein MSA + RNA rMSA
```

`<target>` is one of `9s1d 9j5p 13fn 13fk 11zj 9sfq 9sdf 9sdq 21hp 21km`, `<arm>` is `declared` or
`parent`; each directory holds 25 gzipped mmCIF files, 5 seeds × 5 samples.

```bash
gunzip -c experiments/modified_nt/structures/9sfq/declared_msa/9sfq_declared_msa_seed_101_sample_0.cif.gz | head -40
```

Raw model output — no relax, no pLDDT restore, no 5′-phosphate repair — so these are the exact
files the scorer read; the B-factor column carries pLDDT. Per-run code revision, input hash and
reproducibility flag are in `structures/MANIFEST.tsv`; `structures/README.md` has the layout in
full.

---

## What was run

Each target was folded in **four configurations**, the crossing of two deliberate variables, with
5 seeds × 5 samples in each:

| | `declared` | `parent` |
|---|---|---|
| **protein MSA + RNA rMSA** | true sequence, modified residues named as themselves | same sequence, each modified residue replaced by its canonical parent |
| **no MSA** | " | " |

10 targets × 2 arms × 2 conditions × 25 structures = **1,000 predictions**.

The two variables answer two separate questions:

- **The arms** (`declared` vs `parent`) ask whether *telling* the model a residue is modified
  changes what is built at that position — **Q2** below. Both arms are also scored internally,
  modified residues against the canonical residues of the same structure, which asks whether
  modified positions are built as accurately as their neighbours — **Q1**.
- **The MSA conditions** ask how much of the answer depends on having alignments at all. The
  full-alignment condition is the one closest to how the checkpoint was trained and deployed and
  is reported first throughout; the MSA-free series follows as a secondary comparison. They are
  never pooled.

A third input variable — the **content of the evaluation set itself** — is measured rather than
predicted, and is the reason the rest exists.

---

## Measurement 1 — how many modified nucleotides are in the shipped evaluation set?

Every reference structure shipped in `benchmark/data/` was counted: the 27 external evaluation
targets plus the 5 released internal ones.

| | |
|---|---|
| Reference structures containing RNA | **32** |
| Total RNA residues in polymer chains | **4,910** |
| Non-canonical residues | **1** |
| **Fraction modified** | **0.02 %** |
| Structures with at least one modified residue | **1 of 32** |

The single exception does not survive inspection. It is `CBV` at 9G4Q chain A position 2 — a
cytidine carrying a bromine atom (`… C5 C6 BR`), a heavy-atom derivative for crystallographic
phasing, not a biological modification.

**The shipped evaluation set therefore contains no biologically modified nucleotides at all.** Its
headline TM-score and lDDT are silent on modified-residue accuracy: the question never arises in
them. (References ship for 32 of the 60 evaluation targets; the 28 unreleased internal targets were
not inspected, so this is a statement about what ships, not about all 60.)

This is what the rest of the directory responds to. The targets folded here are PDB depositions
**after the training cutoff**, chosen for carrying modified residues at all — from 1 site (13FN,
13FK) to 16 (9SFQ, 9SDF).

---

## Provenance

| | primary condition | secondary condition |
|---|---|---|
| checkpoint | `nucleo_post_casp` (the single released checkpoint), with its config copy | same |
| code revision | **`d36196e+dirty`** | **`e1a289a`** (9SDQ: `db8d828`) |
| **MSA** | **protein MSA + RNA rMSA on every chain** | **off** |
| sampling | seeds 101–105 × `N_sample` 5 = **25 structures per arm** | same |
| templates | off | off |
| relax | none — raw predicted coordinates are scored | same |
| reference | biological assembly 1 of the deposited entry | same |
| CCD | `components.v20240608.cif` plus a custom supplement (`supplement_components_20261001.cif`) | same |
| scoring | OpenStructure 2.11.1 via `benchmark/scoring` | same |
| hardware | NVIDIA H100 80 GB | same |

**Templates-on is the deployed configuration and was not measured here.**

### The alignments

RNA alignments were computed with rMSA against **RNAcentral (48,053,536 sequences) and Rfam
(4,336 covariance models)**, built for this experiment. NCBI `nt` was **not** staged, so these
alignments are shallower than the ones the checkpoint was trained on. Protein alignments are
MMseqs2/ColabFold against UniRef30 + the ColabFold environmental database.

Depth is recorded per chain, not assumed. Every chain in the experiment got an alignment file;
five RNA chains came back query-only.

| target | RNA chains (depth) | protein chains (depth) |
|---|---|---|
| 9J5P | 89 nt: **30,074** | 170 aa: 14,794 |
| 9SDF | 86 nt: **23,818** | 432 aa: 15,210 |
| 9SFQ | 86 nt: **23,545** | 432 aa: 15,210 |
| 13FN | 76 nt: **20,067** | 211 aa: 7,541; 354 aa: 19,372 |
| 9SDQ | 498 nt: 4,412 | 12 chains, 3,870 – 11,789 |
| 11ZJ | 23 nt: 75; 18 nt: 1 | 864 aa: 10,839 |
| 9S1D | 24 nt: 8; 24 nt: 1; 14 nt: 1 | **none (RNA-only target)** |
| 13FK | 16 nt: **3** | 386 aa: 6,033 |
| 21HP, 21KM | 8 nt: 1 | 220 aa: 1,552 |

**9S1D is the weakest-input target, not a control.** It is the only RNA-only target, its three
chains align to 8, 1 and 1 sequences, and it therefore received almost no information from this
condition. Its numbers barely move between the two conditions for that reason.

---

## How accuracy is measured

Every number is **per-residue lDDT from OpenStructure 2.11.1**, through `benchmark/scoring`, the
repository's scoring authority. No proxy metric appears in the results. TM-score and C1′ RMSD
appear only in the fold gate, to decide which targets are worth analysing locally; they are global
measures and nearly blind to one residue's chemistry.

Each target is predicted in **two arms**:

| arm | the input the model was given |
|---|---|
| **declared** | the true sequence, modified residues named as themselves (`PSU`, `2MG`, `T6A`, …) |
| **parent** | the same sequence, each modified residue replaced by its canonical parent |

The two arms' inputs were diffed programmatically: all 20 pairs are identical apart from the MSA
paths and the run name.

Two measures are reported, and they are not the same thing:

| measure | what it captures |
|---|---|
| **local lDDT** | OST per-residue lDDT. Counts distances from the residue's atoms to **every** reference atom within 15 Å, so it is dominated by whether the residue is correctly *placed* in its neighbourhood. |
| **within-residue reconstruction** | OST per-**atom** lDDT over the residue's own atoms only, restricted to atoms scored in both arms. Captures how well the residue itself is *built*. |

A residue can be well built and badly placed, or the reverse, so both are needed.

0.05 per-residue lDDT is the smallest difference this design was sized to detect; the power
calculation is in [`README.md`](README.md). Confidence intervals are Student's *t* on the
per-target means, df = *n* − 1. Per-target means and
site-weighted means are both given wherever they disagree, because with target site counts from 1
to 16 the weighting can decide the sign.

---

## Targets, and which folds are sound

Ten targets were predicted; **eight are analysed**. Selection, the coverage gate and the funnel
that produced this set are in [`README.md`](README.md).

Whole-structure agreement in the primary condition, means over 25 structures per arm. C1′ RMSD is
the declared arm. TM-score's `d0` collapses below `SHORT_TARGET_N` (= 54 residues,
`benchmark/scoring`), so for an 8- to 33-nt RNA it cannot rise much above 0.1 however good the
model is; those targets carry the `SHORT_TARGET` flag and are judged on lDDT and RMSD instead.

| target | ref. nt | TM decl | TM par | **ΔTM** | lDDT decl | lDDT par | C1′ RMSD | pLDDT decl | pLDDT par | flags |
|---|---|---|---|---|---|---|---|---|---|---|
| 9S1D | 62 | 0.9144 | 0.8853 | **+0.0291** | 0.943 | 0.922 | 0.7 Å | 94.91 | 95.81 | — |
| 9SDF | 170 | 0.8057 | 0.7989 | +0.0068 | 0.881 | 0.880 | 2.8 Å | 85.45 | 87.65 | `CHAIN_MAP_AMBIGUOUS` |
| 9SFQ | 172 | 0.7693 | 0.7566 | +0.0127 | 0.849 | 0.864 | 3.3 Å | 83.76 | 86.40 | `CHAIN_MAP_AMBIGUOUS` |
| 13FN | 71 | 0.7530 | 0.7351 | +0.0179 | 0.790 | 0.768 | 2.4 Å | 83.73 | 80.97 | — |
| 9J5P | 89 | 0.7525 | 0.7426 | +0.0099 | 0.870 | 0.869 | 2.6 Å | 79.59 | 79.55 | — |
| 9SDQ | 497 | 0.5584 | 0.5695 | −0.0111 | 0.513 | 0.524 | **27.1 Å** | 54.49 | 55.15 | — |
| 11ZJ | 33 | 0.4113 | 0.4232 | −0.0119 | 0.798 | 0.796 | 2.3 Å | 82.55 | 85.26 | `SHORT_TARGET` |
| 13FK | 12 | 0.3594 | 0.3379 | +0.0215 | 0.683 | 0.724 | 2.0 Å | 92.55 | 88.64 | `SHORT_TARGET` |
| 21HP | 8 | 0.0571 | 0.0765 | −0.0194 | 0.338 | 0.397 | 5.4 Å | — | — | `SHORT_TARGET` |
| 21KM | **4** | 0.0475 | 0.0260 | +0.0215 | — (`TOOL_FAILURE`) | — | 2.3 Å | — | — | `SHORT_TARGET` |

**Two targets are excluded.** 21KM's reference has four modelled nucleotides, which cannot serve
as a reference — OST's lDDT fails on it outright. 21HP is excluded on lDDT (0.34), not on TM.

**One analysed target fails the fold gate.** 9SDQ, the *Arabidopsis thaliana* 40S ribosomal
subunit head, is an isolated ribosomal domain whose C1′ RMSD of 27 Å means it is not folded. It is
kept in the tables with that warning, and its reference required the repair in
`scripts/ost_seqres_patch.py`.

**One analysed target is unpaired.** 9J5P's `A1L3P` is typed non-polymer in the CCD, so OST does
not score it inside the polymer under its own name — but does once it is renamed to the canonical
parent. The arms would be averaged over different residues, so the pairing gate marks the target
`paired = False` rather than differencing them: it is excluded from Q2, and its Q1 declared-arm
figure rests on **one residue, `MIA`**, while its parent-arm figure is over both sites.

**The two arms are close globally**, and at the targets that matter most for Q2 they are
indistinguishable: at 9SFQ and 9SDF, which carry 32 of Q2's 39 sites, ΔTM is +0.013 and +0.007
while the local Δ is −0.015 in both, so the local figures are not an artefact of one arm folding
worse overall. The largest ΔTM is 9S1D's +0.029, at a target whose local Δ is −0.005.

---

## Measurement 2 (Q1) — are modified residues built as well as the canonical residues around them?

**The question:** within one arm, do modified residues score below the canonical residues of the
same structure? Measured on the **intact** deposited reference, because Q1 is about how well the
modification itself is built, including the atoms that make it modified.

Every row is the **declared** arm — the model was given the true sequence, each modified residue
named as itself. All cells are n = 25 structures.

| target | sites | canonical lDDT | **Δ modified − canonical** |
|---|---|---|---|
| 9SFQ | 16 | 0.853 | **−0.002** |
| 9SDF | 16 | 0.867 | **−0.002** |
| 13FK | 1 | 0.535 | **−0.022** |
| 9S1D | 3 | 0.944 | **−0.034** |
| 11ZJ | 2 | 0.754 | **−0.106** |
| 9SDQ | 6 | 0.533 | **−0.118** |
| 13FN | 1 | 0.737 | **−0.296** |
| 9J5P | 1 of 2 | 0.832 | **−0.647** |

| | value |
|---|---|
| **site-weighted (45 sites)** | **−0.031** |
| mean per target (n = 7) | −0.083, 95 % CI [−0.180, +0.015] |
| targets exceeding the 0.05 threshold | **3 of 7** (11ZJ, 9SDQ, 13FN) |
| sign | negative in **8 of 8** |

The modifications: `1MA OMC OMU` at 9S1D; `OMU SRA` at 11ZJ; `T6A` at 13FN; `G7M` at 13FK;
`1MA 2MG 4SU MIA OMC PSU A1I9V` at 9SFQ and 9SDF, 8 positions in each of two identical tRNA
copies; `4AC I2T OMC OMG OMU` at 9SDQ; `MIA` at 9J5P, whose second site `A1L3P` OST cannot score
inside the polymer, so that target is one residue and is left out of the summary row.

Seed-to-seed spread of Δ runs 0.002 to 0.051 across targets, below every value in the table except
13FK's. The figures above are the no-stereochecks channel; the stereochecked channel agrees in
sign at all eight targets and is in `results/q1_intact_msa.tsv`.

**What the table shows**, bearing in mind that this is eight targets.

1. **Δ is negative everywhere.** Modified residues score below the canonical residues of the same
   structure at all eight targets. The site-weighted figure is −0.031 and the per-target mean
   −0.083.

2. **It is near zero where the fold is good.** 9SFQ and 9SDF both give **−0.002**, two orders of
   magnitude below the threshold, with a seed spread of 0.002–0.003. At those two targets the
   model builds `PSU`, `1MA`, `2MG`, `4SU`, `MIA`, `OMC` and `A1I9V` about as well as the A/C/G/U
   beside them. They carry 32 of the 45 sites between them — but they are the same tRNA–synthetase
   system 1 nt apart, in two copies each, so that is one observation repeated, not 32.

3. **The size does not track the modification.** `MIA` is the clearest case: at 9J5P it is the only
   scored residue and gives −0.647, while at 9SFQ and 9SDF it sits among 8 positions whose combined
   deficits are −0.002. The same chemistry spans the full range of the table, so what differs
   between targets is the context.

4. **Nothing above the threshold is both well folded and well sampled.** Every target that passes
   the fold gate with three or more scored sites is below 0.05 (9SFQ −0.002, 9SDF −0.002,
   9S1D −0.034). The four above it are a two-site target (11ZJ −0.106), two single residues
   (13FN −0.296, 9J5P −0.647) and a failed fold (9SDQ −0.118). A single residue in a 12- to 76-nt
   reference is an anecdote — and 13FK, also a single residue, lands at −0.022, so one site points
   in no consistent direction.

### The model's own confidence

pLDDT at modified sites minus pLDDT at canonical sites, declared arm, same 25 structures:

| target | 9S1D | 9SFQ | 9SDF | 13FK | 11ZJ | 9SDQ | 13FN | 9J5P |
|---|---|---|---|---|---|---|---|---|
| ΔpLDDT | +0.7 | −0.3 | −0.6 | +4.0 | **+5.5** | **−7.6** | **−8.5** | **−16.8** |

The two largest deficits carry the two largest warnings: 9J5P's `MIA` is flagged 17 pLDDT points
below its canonical neighbours and 13FN's `T6A` 9 points below. At 11ZJ and 13FK the model is
*more* confident at the modified sites than at the canonical ones while scoring worse there — a
confident error at 11ZJ in particular, where the deficit is −0.106.

### Confounds

| # | confound | status |
|---|---|---|
| 1 | **Position.** Modifications sit at functionally special places — anticodon loop, catalytic core — possibly harder to predict for reasons unrelated to chemistry. | **This is the dominant effect**, and it is quantified by the `parent` arm in Q2: at six of seven paired targets the same deficit is reproduced when those positions are built as plain A/C/G/U, so most of the Q1 column is a property of the position rather than of the chemistry. |
| 2 | **The positional control is itself biased.** Table 1 uses the intact reference, so the parent arm is charged for the modification's missing atoms — most at the largest modifications. | **Not corrected.** This inflates the parent Δ, most at 13FN, 13FK and 9J5P. The decomposition in point 3 is therefore an **upper bound** on the positional share. |
| 3 | **Fold quality.** A deficit inside a structure whose canonical residues score 0.53 largely reports that the fold failed. | **Not controlled; stratified instead.** Canonical lDDT spans 0.944 to 0.533. Values are reported per target and the fold-gate verdict is carried beside them. |
| 4 | **Memorisation.** tRNA and rRNA families are near-duplicated in `train_pdb`, which has no redundancy removal. **Five of eight analysed targets are tRNA or rRNA** (13FN, 9J5P, 9SFQ, 9SDF tRNA; 9SDQ 18S rRNA). | **Not controlled.** No memorisation control was run. A good score on a tRNA is not evidence of generalisation — and the two targets with the smallest deficit, 9SFQ and 9SDF at −0.002, are tRNA. |
| 5 | **The arms are separate predictions**, differing everywhere, not one structure with a residue swapped. | **Not controllable.** Canonical baselines differ between arms by up to 0.017 (13FK excepted, at 0.153, where the parent arm folds differently), which is why both are tabulated. |
| 6 | **Evidence units.** 9SFQ and 9SDF are the same tRNA–synthetase system 1 nt apart; their 32 sites are 8 positions × 2 copies × 2 entries. | **Acknowledged.** They are the two targets carrying point 2 of the reading, so the strongest claim in this document rests on the least independent pair of rows. |
| 7 | **Condition.** One checkpoint, one alignment setup, templates off, raw coordinates, protein-bound context. | **Stated, and varied once.** The MSA-free series below is the only other condition measured. |
| 8 | **The alignments are shallower than the model's training alignments.** rMSA over RNAcentral + Rfam, with NCBI `nt` omitted. | **Stated, not varied.** Absolute accuracy here is a lower bound on what the full training-time alignment stack would give. |

---

## Measurement 3 (Q2) — does declaring the modification change the structure?

**The question:** at the same positions, does naming the modification change what is built?

Both arms are scored against **shared-atom references**: each modified reference residue is reduced
to the atoms it shares with its canonical parent, and two copies are written, identical in atoms
and coordinates and differing only in naming. Without this the parent arm would be charged for the
modification's extra atoms, which it was never given. Q2 rests on six targets — 9SDQ has no
shared-atom reference and 9J5P is unpaired. All cells are n = 25 structures.

| target | sites | declared | parent | **Δ** |
|---|---|---|---|---|
| 13FK | 1 | 0.515 | 0.091 | **+0.424** |
| 13FN | 1 | 0.420 | 0.326 | **+0.094** |
| 9S1D | 3 | 0.911 | 0.915 | **−0.005** |
| 9SFQ | 16 | 0.853 | 0.868 | **−0.015** |
| 9SDF | 16 | 0.867 | 0.882 | **−0.016** |
| 11ZJ | 2 | 0.649 | 0.688 | **−0.039** |

**The weighting decides the sign.** The mean over targets is **+0.074** (95 % CI −0.113 to +0.260),
but the two positive targets are one residue each while the two 16-site tRNA targets are negative,
so weighting by site gives **−0.002** over 39 sites. Subtracting each target's own canonical
baseline — the cleaner estimator, since it removes any whole-structure shift between the arms —
gives **+0.047** (95 % CI −0.077 to +0.171), negative at four of six targets.

**One target carries the mean.** Dropping 13FK takes +0.074 to **+0.004**; dropping any other
target leaves it between +0.070 and +0.096. Every one of those intervals spans zero. Against a
threshold of 0.05, **these data do not establish an effect in either direction.**

Two secondary measures agree with the table and add nothing to it: per-atom reconstruction over
each residue's own atoms tracks the figures above to within 0.006 at every target, and splitting
backbone from base changes the picture only at 9S1D, 9SFQ and 9SDF, where the backbone moves down
while the base moves up by a comparable amount. Both are in `results/atom_quality_*_msa.tsv`.

### 13FK

13FK's +0.424 is not one outlier or a bimodal split: its 25 declared structures run 0.222–0.715
and its 25 parent structures 0.081–0.108, two fully disjoint distributions. Something real happens
at that residue, and this experiment cannot say what. Its RNA alignment has 3 sequences while its
386-residue protein partner has 6,033, so the protein path cannot be excluded; the effect is
confined to the modified site, with global TM and lDDT moving by less than 0.03 and in opposite
directions between the arms. 13FK is a dimethyltransferase bound to its monomethylated RNA
substrate, so `G7M` is the mark the enzyme itself makes — an observation about one target, not a
mechanism.

---

## The MSA-free series

The same ten targets, arms and seeds, predicted with **no alignments on any chain**. It is
reported because it bounds how much of the primary result depends on the alignments.

### Q1 without alignments

| target | sites | declared canon | declared Δ | parent Δ |
|---|---|---|---|---|
| 9SDF | 8 × 2 | 0.702 | **+0.0087** | −0.0139 |
| 9SFQ | 8 × 2 | 0.683 | −0.0279 | −0.0167 |
| 9S1D | 3 | 0.948 | −0.0339 | −0.0510 |
| 9SDQ | 6 | 0.256 | −0.0846 | −0.0859 |
| 11ZJ | 2 | 0.760 | −0.1011 | −0.1161 |
| 13FK | 1 | 0.388 | −0.1463 | −0.2807 |
| 13FN | 1 | 0.702 | −0.5539 | −0.6159 |
| 9J5P *(unpaired)* | 1 of 2 | 0.820 | −0.6407 | −0.7094 |

Site-weighted over the seven paired targets: **−0.0404**. Per-target mean −0.1342 (95 % CI −0.312
to +0.044). Four of seven exceed 0.05. The parent deficit equals or exceeds the declared one at six
of seven, as in the primary condition.

### Q2 without alignments

| target | positions | declared | parent | **Δ** | within-residue Δ |
|---|---|---|---|---|---|
| 9S1D | 3 | 0.9135 | 0.9131 | **+0.0004** | −0.0025 |
| 11ZJ | 2 | 0.6611 | 0.6878 | **−0.0268** | −0.0269 |
| 13FN | 1 | 0.1690 | 0.1274 | **+0.0417** | +0.0398 |
| 13FK | 1 | 0.2417 | 0.0947 | **+0.1470** | +0.1475 |
| 9SFQ | 8 × 2 | 0.6580 | 0.7327 | **−0.0748** | −0.0805 |
| 9SDF | 8 × 2 | 0.7100 | 0.7437 | **−0.0337** | −0.0362 |

Mean per target **+0.0090** (95 % CI −0.073 to +0.091); site-weighted **−0.0410**; DiD **+0.0059**
(95 % CI −0.066 to +0.078); signs `+ − + + − −`. As in the primary condition, 13FK decides the
sign: dropping it gives −0.0186.

---

## Measurement 4 — what the alignments changed

This comparison is **not** the question this experiment asks, and the two conditions are reported
side by side rather than pooled. It matters only because it determines how much weight the primary
numbers can carry.

### Fold quality

| target | TM (no MSA → MSA) | RNA per-residue lDDT, canonical sites | C1′ RMSD |
|---|---|---|---|
| **9SDF** | 0.450 → **0.806** | 0.702 → **0.867** | 18.5 Å → **2.8 Å** |
| **9SFQ** | 0.444 → **0.769** | 0.683 → **0.853** | 18.0 Å → **3.3 Å** |
| **9SDQ** | 0.140 → **0.558** | 0.256 → **0.533** | 54.0 Å → 27.1 Å (still failing) |
| 13FN | 0.696 → 0.753 | 0.702 → 0.737 | 3.2 Å → 2.4 Å |
| 13FK | 0.334 → 0.359 | 0.388 → 0.535 | 2.1 Å → 2.0 Å |
| 9J5P | 0.745 → 0.753 | 0.820 → 0.832 | 2.6 Å → 2.6 Å |
| 11ZJ | 0.407 → 0.411 | 0.760 → 0.754 | 2.2 Å → 2.3 Å |
| 9S1D | 0.922 → 0.914 | 0.948 → 0.944 | 0.7 Å → 0.7 Å |
| 21HP | 0.068 → 0.057 | — | 4.9 Å → **5.4 Å** |

Three targets change substantially, and all three are large protein-bound assemblies. At 9SFQ and
9SDF the alignments fix **both** the local RNA fold (per-residue lDDT at canonical sites +0.17) and
the placement of the two tRNA copies relative to the synthetase (C1′ RMSD 18 Å → 3 Å). Their
**whole-complex** lDDT moves much less, 0.79 → 0.85, and understates the RNA improvement, because
it is dominated by the 432-residue protein; the RNA-only column above is the one to read. 9SDQ
improves by 0.42 TM and still fails the fold gate at 27 Å.

Three targets are unchanged within noise (9S1D, 11ZJ, 9J5P) and **21HP gets worse**: its declared
arm's C1′ RMSD rises from 4.9 to 5.4 Å and the fraction of its structures under 5 Å falls from 0.52
to 0.20. 21HP is an 8-nt RNA with a query-only alignment; both values straddle the threshold and
neither deserves weight, but the direction is recorded.

9S1D is the one target where no change is *expected*: it is RNA-only, its three chains aligned to
8, 1 and 1 sequences, and its Q1 deficit moves by 0.0002.

### What it changed in the answers

| | no MSA | MSA |
|---|---|---|
| Q1 site-weighted deficit | −0.0404 | **−0.0311** |
| Q1 targets over 0.05 | 4 of 7 | **3 of 7** |
| Q1 at 9SFQ / 9SDF (32 of 45 sites) | −0.028 / +0.009 | **−0.002 / −0.002** |
| Q2 per-target mean | +0.009 | +0.074 |
| Q2 site-weighted | −0.041 | **−0.002** |
| Q2 decided by 13FK | yes | yes |

Q1 looks the same in both conditions — negative everywhere, mostly positional, and smallest where
the fold is good. The alignments sharpen that last part: they move 9SFQ and 9SDF from a 0.68–0.70
canonical baseline to 0.85–0.87, and at the higher baseline the modified sites track the canonical
ones almost exactly. Q2 is unresolved in both.

A ceiling effect is the obvious alternative reading of the shrinking deficits at 9SFQ and 9SDF: at
a canonical lDDT of 0.85 there is less room for a negative delta than at 0.68. It cannot be
separated from a genuine improvement with these data.

---

## Checks run on these numbers

**Every reference is self-scored.** Each shared-atom reference is scored against itself and must
load, return lDDT exactly 1.0, and cover the same residue set on both channels. All fourteen pass —
seven targets × two variants; 9SDQ has no shared-atom reference, which is why it is absent from
Table 2.

**Contrasts are verified paired.** Before two arms are differenced their scored residue *sets* are
compared, not their counts, which a compensating swap would satisfy. A target whose arms differ is
marked `paired = False` and excluded from summaries. This fired at 9J5P. Every other analysed
target carries `paired = True` on both channels in both conditions.

**The channel is enforced.** Stereochecked lDDT *removes* a residue whose bonds fall outside
tolerance rather than penalising it, and judges it against the dictionary of whatever it is named.
Since the arms name the same residue differently, a cross-arm comparison on that channel would use
two different dictionaries; the scoring code refuses to combine shared-atom references with it.
Q1 was run on both the stereochecked and the no-stereochecks channel, and the two agree in sign
at every target.

**Realised sample size is recorded, not assumed.** Every cell in Tables 1 and 2 is n = 25 in both
conditions; the 40 target × condition × arm cells of the global table all hold exactly 25
structures. No structure was dropped for an OST failure or a chain-mapping failure. The only
non-OK metric anywhere is 21KM's `lddt_ost`, `TOOL_FAILURE` on all 100 of its rows, because its
reference has four modelled residues.

**The two conditions are scored identically**, in one pass of the same code against the same
references, with `condition` as a column rather than as a separate table, so the comparison cannot
be confounded by a change in the scoring path.

**Alignment depth is recorded per chain**, written by each prediction job to
`latest/msa_depths.txt` and reproducible locally with `scripts/msa_depth_report.py`: 34 chains, 0
without an alignment file, 5 query-only.

---

## What was not measured

- **The modification's own atoms.** Both Q2 measures are restricted to atoms the parent also has,
  so the extra atoms — the only thing declaring can add — are scored in neither table. The
  placement of those atoms within the declared arm was not measured.
- **Whether 13FK's effect is chemical or protein-driven.** The decisive arm — 13FK declared with
  the protein alignment but no RNA alignment — was not run.
- **Memorisation** of near-duplicate tRNA/rRNA families from training.
- **Templates-on**, the deployed configuration.
- **The full training-time alignment stack**: NCBI `nt` was omitted from the rMSA search.
- Base RMSD, glycosidic χ, sugar pucker and DSSR base-pair agreement.

---

## Files

| path | contents |
|---|---|
| `stage1_gates/reference_coverage.tsv` | the eligibility table, per chain |
| `scripts/reference_coverage_gate.py` | the coverage criterion |
| `scripts/build_shared_ref.py` | shared-atom references, with self-score verification |
| `scripts/build_msa_inputs.py` | writes `unpairedMsaPath` for RNA and protein chains into the inputs |
| `scripts/build_rna_queries.py` | the unique RNA queries, keyed by sequence hash |
| `scripts/rmsa_db_fetch.slurm`, `scripts/rmsa_db_build.slurm` | staging and building RNAcentral + Rfam |
| `scripts/rmsa_one.slurm` | one rMSA search, staged to a checked a3m |
| `scripts/msa_depth_report.py` | per-chain alignment depth |
| `scripts/per_residue_sweep.py` | per-residue lDDT sweep, both channels, pairing gate |
| `scripts/shared_atom_quality.py` | within-residue reconstruction (per-atom lDDT) |
| `scripts/ost_seqres_patch.py` | reference repair for entries OST refuses to load |
| `inputs_msa/` | the 20 input JSONs of the primary condition |
| `results/scores_cmp_*.tsv` | global TM, lDDT and C1′ RMSD per structure, **both conditions**, with flags |
| `results/q1_*_msa.tsv`, `results/pres_cmp_nostereo_msa.tsv`, `results/atom_quality_*_msa.tsv` | the primary-condition tables, each with a per-structure companion |
| `results/q1_*.tsv`, `results/pres_cmp_nostereo_nomsa.tsv`, `results/atom_quality_*.tsv` | the same tables for the MSA-free series |
| `structures/<target>/<arm>_msa/` | the 500 predicted structures of the **primary** condition, gzipped mmCIF |
| `structures/<target>/<arm>/` | the 500 of the MSA-free series |
| `structures/MANIFEST.tsv` | per target × arm × condition: code revision, input hash, reproducibility flag |

All 1,000 structures are committed (205 MB). Every one of the 1,000 rows across
`results/scores_cmp_*.tsv` resolves to a file under `structures/`, the `condition` column choosing
between `<arm>/` and `<arm>_msa/`. All 20 primary-condition runs reproduce from the committed
input: `inputs_msa/` holds machine-independent placeholders, and the sha256 after the substitution
`predict_arm.slurm` performs matches each job's recorded input hash exactly. See
`structures/README.md`.
