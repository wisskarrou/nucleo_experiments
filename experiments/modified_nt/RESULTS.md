# Modified nucleotides in Nucleo: how well are they built?

RNA is chemically modified in the cell — pseudouridine, 2′-O-methylation, the hypermodified
nucleosides of the tRNA anticodon loop. Nucleo accepts these residues as input. This experiment asks
two questions about what it does with them.

- **Q1** — Are modified residues built as accurately as the canonical residues around them?
- **Q2** — Does *telling* the model a residue is modified change the structure at that position,
  compared with giving it the plain canonical parent?

Both are answered in the **full-alignment condition**: rMSA alignments for every RNA chain and
ColabFold alignments for every protein chain. That is the condition closest to how the checkpoint
was trained and how it is deployed, and it is the primary result throughout. An MSA-free series over
the same targets, arms and seeds is reported afterwards as a secondary comparison.

**Answers, in one line each.**

> **Q1 — Modified residues score below the canonical residues of the same structure at every
> target, but the deficit is near zero wherever the fold is good and the evidence is thickest.**
> At the two tRNA–synthetase targets, which carry 32 of the 45 scored sites, the deficit is
> **−0.002** per-residue lDDT — indistinguishable from none. It exceeds the pre-registered 0.05 at
> three of seven paired targets (11ZJ −0.106, 9SDQ −0.118, 13FN −0.296) and reaches −0.647 at the
> single scored residue of 9J5P. **At six of those seven targets the plain canonical parent placed
> at the same position shows the same deficit or a larger one**, so most of what is measured is a
> property of the position, not of the chemistry.
>
> **Q2 — Not established, in either direction.** Declaring the modification shifts per-residue lDDT
> by **+0.074** per target (95 % CI −0.113 to +0.260) but **−0.002** site-weighted. One target,
> 13FK, supplies the whole per-target mean: drop it and the mean is **+0.004**. Subtracting each
> target's own canonical baseline leaves **+0.047**, negative at four of six targets. No effect of
> the pre-registered size (0.05) is demonstrated or excluded.

---

## Why this experiment exists

Nucleo's published evaluation cannot answer either question, because modified nucleotides are almost
absent from it. Measured over every reference structure shipped in `benchmark/data/` — the 27
external evaluation targets plus the 5 released internal ones:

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

The only way to get an answer is to fold structures that do contain them. The targets below are PDB
depositions **after the training cutoff**, chosen for carrying enough modified residues to support
per-residue statistics rather than a single anecdote — from 1 site (13FN, 13FK) to 16 (9SFQ, 9SDF).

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

**On the two revisions.** The conditions were predicted three days apart and the mirror moved on
between them. `git diff e1a289a d36196e -- nucleo/ configs/ runner/ benchmark/` is **empty**: the
model, its configuration and the scoring code are byte-identical, and the uncommitted `+dirty`
files are all under `experiments/modified_nt/scripts/`. The two conditions are therefore
comparable. Note that `results/scores_cmp_*.tsv` records `d36196e+dirty` in its `code_rev` column
for *both* conditions — that column reports the revision of the **scoring** job, not of the
prediction. The prediction revisions are the ones above, read from each run's `.meta`.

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

---

## Which targets are analysable

Run before the per-residue work, to establish that a local failure is local rather than a wrong
fold. The gate uses the whole `ScoreRecord` — lDDT and C1′ RMSD alongside TM, with the flags — and
not TM alone. **TM alone was the first attempt and it was wrong for the small targets**: TM-score's
`d0` collapses below `SHORT_TARGET_N` (= 54 residues, `benchmark/scoring`), so an 8- or 16-nt RNA
cannot score much above 0.1 however good the model is. `benchmark/scoring` flags exactly this as
`SHORT_TARGET`, and the flag was not read.

Primary condition, declared arm, means over 25 structures:

| target | TM | lDDT (decl/par) | C1′ RMSD | ref. residues | flags | verdict |
|---|---|---|---|---|---|---|
| 9S1D | 0.91 | 0.943 / 0.922 | 0.7 Å | 62 | — | usable |
| 9SDF | 0.81 | 0.881 / 0.880 | 2.8 Å | 170 | `CHAIN_MAP_AMBIGUOUS` | usable |
| 9SFQ | 0.77 | 0.849 / 0.864 | 3.3 Å | 172 | `CHAIN_MAP_AMBIGUOUS` | usable |
| 13FN | 0.75 | 0.790 / 0.768 | 2.4 Å | 71 | — | usable |
| 9J5P | 0.75 | 0.870 / 0.869 | 2.6 Å | 89 | — | usable |
| 9SDQ | 0.56 | 0.513 / 0.524 | **27.1 Å** | 497 | — | **fails the fold gate; reported, flagged** |
| 11ZJ | 0.41 | 0.798 / 0.796 | 2.3 Å | 33 | `SHORT_TARGET` | usable — TM is not a fold measure here |
| 13FK | 0.36 | 0.683 / 0.724 | 2.0 Å | 12 | `SHORT_TARGET` | usable — same |
| 21KM | 0.05 | — (`TOOL_FAILURE`) | 2.3 Å | **4** | `SHORT_TARGET` | excluded: insufficient reference |
| 21HP | 0.06 | 0.338 / 0.397 | 5.4 Å | 8 | `SHORT_TARGET` | excluded: genuinely poor |

**Eight targets are analysable, seven of them paired.** 21KM is excluded because four modelled
nucleotides cannot serve as a reference — OST's lDDT fails on it outright — and 21HP on lDDT, not
on TM. 9SDQ is kept in the tables with an explicit warning: its C1′ RMSD of 27 Å means the subunit
head is not folded, and its row should be read as a description of a failed structure.

Eligibility was decided earlier, on reference coverage, by `scripts/reference_coverage_gate.py`:
a target passes if coverage is ≥ 0.90, **or** if every missing stretch is short (no internal gap and
no terminal truncation over 20 nt).

| target | input nt | modelled | coverage | 3′ truncation | largest internal gap | verdict |
|---|---|---|---|---|---|---|
| 9S1D | 62 | 62 | 1.00 | 0 | 0 | pass |
| 9J5P | 89 | 89 | 1.00 | 0 | 0 | pass |
| 9SFQ | 172 | 172 | 1.00 | 0 | 0 | pass |
| 9SDF | 172 | 172 | 1.00 | 0 | 0 | pass |
| 9SDQ | 498 | 497 | 1.00 | 0 | 0 | pass |
| 13FN | 76 | 71 | 0.93 | 3 | 2 | pass |
| 21HP | 8 | 8 | 1.00 | 0 | 0 | pass |
| 13FK | 16 | 14 | 0.88 | 0 | 0 | pass (2 nt missing at the 5′ end) |
| 11ZJ | 41 | 33 | 0.80 | 6 | 0 | pass |
| 21KM | 8 | 4 | 0.50 | 3 | 0 | pass on the rule, **excluded**: 4 modelled residues is not a reference |
| 9H8G / 9H9J / 9H9L / 9H9N | 1541 | 1078 | 0.70 | 8 | **455** | excluded |
| 9H9I / 9H9M | 1541–1622 | 456–477 | 0.29–0.30 | — | 930 nt missing at the 5′ end | excluded |
| 9XTC / 9XTD / 9XTE | 1542 | 1026–1176 | 0.67–0.76 | 7–8 | **179–268** | excluded |

**The nine excluded entries are masked domain reconstructions.** Their titles say so — 9H9I is
"Complex 2 **(HEAD)**", 9H9L "Complex 3 **(BODY)**" — and the split is exact: 9H9I models residues
931–1386, and 9H9L's single 455-residue gap *is* 931–1386. Zero overlap; together they are the
whole 16S. Nucleo would have been asked for a complete 1,541-nt rRNA and scored against one domain
of it. They are also not independent: 9H8G/9H9I/9H9J/9H9L/9H9M/9H9N are domain views of one
30S–GE81112 particle and 9XTC/9XTD/9XTE of one *E. coli* ΔlepA 30S. Two particles, not nine
targets. The scale-up that was meant to take this experiment to roughly twelve targets yielded
**one** usable target, 9SDQ.

### 9SDQ is a domain reconstruction too

9SDQ is the *Arabidopsis thaliana* 40S ribosomal subunit **head**. It passes the coverage gate for
a reason that is real but narrow: its depositor placed only the head's own 498 nt in SEQRES, so the
predicted molecule and the reference are the same object — unlike 9H9I, where the input was the
full 1,541-nt 16S. The task is well posed, but it is an isolated ribosomal domain, it fails the
fold gate at 27 Å, and its canonical lDDT of 0.533 is the lowest of the analysed set. Its reference
required the SEQRES repair in `scripts/ost_seqres_patch.py`.

### 9J5P: present, but only half scorable

9J5P passes coverage yet is **excluded from Q2 and unpaired in Q1**. Its `A1L3P` is typed
non-polymer in the CCD, so OST does not score it inside the polymer under its own name — but does
once it is renamed to the canonical parent. The arms would therefore be averaged over different
residues, and the pairing gate marks the target `paired = False` rather than differencing them.
Its declared-arm figure rests on **one residue, `MIA`**; its parent-arm figure is over both sites,
so the two are not strictly comparable.

---

## Table 1 — Q1: are modified residues built as well as the canonical residues around them?

**The question:** within one arm, do modified residues score below the canonical residues of the
same structure? Measured on the **intact** deposited reference, because Q1 is about how well the
modification itself is built, including the atoms that make it modified.

Δ is modified minus canonical **within an arm**. All cells n = 25; `sd` is across the 25 structures
and `seed sd` across the five seed means. The primary channel is **no-stereochecks**, because
stereochecked lDDT removes a residue whose bonds fall outside tolerance rather than penalising it;
both channels are given and they agree in sign everywhere.

| target | modifications | sites | declared canon | **declared Δ** | declared Δ (stereochecked) | parent Δ | sd (seed sd) |
|---|---|---|---|---|---|---|---|
| 9SFQ | 1MA, 2MG, 4SU, MIA, OMC, PSU, A1I9V | 8 × 2 | 0.853 | **−0.0019** | −0.0213 | −0.0446 | 0.008 (0.003) |
| 9SDF | 1MA, 2MG, 4SU, MIA, OMC, PSU, A1I9V | 8 × 2 | 0.867 | **−0.0019** | −0.0085 | −0.0459 | 0.007 (0.002) |
| 13FK | G7M | 1 | 0.535 | **−0.0215** | −0.1218 | −0.2944 | 0.098 (0.051) |
| 9S1D | 1MA, OMC, OMU | 3 | 0.944 | **−0.0337** | −0.0352 | −0.0573 | 0.008 (0.003) |
| 11ZJ | OMU, SRA | 2 | 0.754 | **−0.1059** | −0.0825 | −0.1155 | 0.016 (0.005) |
| 9SDQ | 4AC, I2T, OMC, OMG, OMU | 6 | 0.533 | **−0.1183** | −0.1743 | −0.0987 | 0.025 (0.012) |
| 13FN | T6A | 1 | 0.737 | **−0.2956** | −0.3567 | −0.5119 | 0.072 (0.022) |
| 9J5P *(unpaired)* | MIA scored; A1L3P not | 1 of 2 | 0.832 | **−0.6466** | −0.6378 | −0.7100 | 0.023 (0.012) |

Summarised two ways over the seven paired targets, because the summary is not weighting-independent:

| | value |
|---|---|
| **site-weighted (45 sites)** | **−0.0311** |
| mean per target (n = 7) | −0.0827, 95 % CI [−0.180, +0.015] |
| targets exceeding the 0.05 threshold | **3 of 7** (11ZJ, 9SDQ, 13FN) |
| sign | negative in **8 of 8** cells |

**What the table shows.**

1. **The deficit is real and consistently signed.** Modified residues score below the canonical
   residues of the same structure in every one of the eight declared-arm cells. The site-weighted
   deficit is −0.031 and the per-target mean −0.083.

2. **But it collapses where the evidence is thickest.** 9SFQ and 9SDF carry 32 of the 45 paired
   sites between them, over 8 modification positions in two identical tRNA copies each, and both
   give **−0.002** — an effect two orders of magnitude below the threshold. Seed sd is 0.002–0.003,
   so these are clean zeros, not noisy ones. At these targets the model builds `PSU`, `1MA`, `2MG`,
   `4SU`, `MIA`, `OMC` and `A1I9V` as well as it builds the A/C/G/U beside them.

3. **Most of the rest is positional, not chemical.** The parent arm is scored at the *same
   positions* with plain A/C/G/U. Its deficit equals or exceeds the declared arm's at **six of the
   seven paired targets** — at 9SFQ and 9SDF by a factor of more than twenty, at 13FK by fourteen. Only 9SDQ, the
   failed fold, has a smaller parent deficit. The positions modifications occupy are harder than
   average regardless of what chemistry is placed there.

4. **The size does not track the modification.** `MIA` is the clearest case: at 9J5P it is the only
   scored residue and gives −0.647, while at 9SFQ and 9SDF it sits among 8 positions whose combined
   deficits are −0.002. The same chemistry spans the full range of the table, so what differs
   between targets is the context.

5. **Nothing above the threshold is both well folded and well sampled.** Every target that passes
   the fold gate with **three or more** scored sites is below 0.05 (9SFQ −0.002, 9SDF −0.002,
   9S1D −0.034). The four cells above it are a two-site target (11ZJ −0.106), two single residues
   (13FN −0.296, 9J5P −0.647) and a failed fold (9SDQ −0.118). A single residue in a 12- to 76-nt
   reference is an anecdote, not a measurement — and 13FK, also a single residue, lands at −0.022,
   so one site gives no consistent answer in either direction.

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
| 1 | **Position.** Modifications sit at functionally special places — anticodon loop, catalytic core — possibly harder to predict for reasons unrelated to chemistry. | **This is the dominant effect.** See point 3 above: at six of seven paired targets the whole deficit is reproduced with no modified chemistry at all. |
| 2 | **The positional control is itself biased.** Table 1 uses the intact reference, so the parent arm is charged for the modification's missing atoms — most at the largest modifications. | **Not corrected.** This inflates the parent Δ, most at 13FN, 13FK and 9J5P. The decomposition in point 3 is therefore an **upper bound** on the positional share. |
| 3 | **Fold quality.** A deficit inside a structure whose canonical residues score 0.53 largely reports that the fold failed. | **Not controlled; stratified instead.** Canonical lDDT spans 0.944 to 0.533. Values are reported per target and the fold-gate verdict is carried beside them. |
| 4 | **Memorisation.** tRNA and rRNA families are near-duplicated in `train_pdb`, which has no redundancy removal. **Five of eight analysed targets are tRNA or rRNA** (13FN, 9J5P, 9SFQ, 9SDF tRNA; 9SDQ 18S rRNA). | **Not controlled.** The pre-registered `memorisation` arm was not run. A good score on a tRNA is not evidence of generalisation — and the cleanest Q1 result in the table, 9SFQ/9SDF at −0.002, is on tRNA. |
| 5 | **The arms are separate predictions**, differing everywhere, not one structure with a residue swapped. | **Not controllable.** Canonical baselines differ between arms by up to 0.017 (13FK excepted, at 0.153, where the parent arm folds differently), which is why both are tabulated. |
| 6 | **Evidence units.** 9SFQ and 9SDF are the same tRNA–synthetase system 1 nt apart; their 32 sites are 8 positions × 2 copies × 2 entries. | **Acknowledged.** They are the two targets carrying point 2 of the reading, so the strongest claim in this document rests on the least independent pair of rows. |
| 7 | **Condition.** One checkpoint, one alignment setup, templates off, raw coordinates, protein-bound context. | **Stated, and varied once.** The MSA-free series below is the only other condition measured. |
| 8 | **The alignments are shallower than the model's training alignments.** rMSA over RNAcentral + Rfam, with NCBI `nt` omitted. | **Stated, not varied.** Absolute accuracy here is a lower bound on what the full training-time alignment stack would give. |

---

## Table 2 — Q2: does declaring the modification change the structure?

**The question:** at the same positions, does naming the modification change what is built?

Both arms are scored against **shared-atom references**: each modified reference residue is reduced
to the atoms it shares with its canonical parent, and two copies are written, identical in atoms and
coordinates and differing only in naming. Without this the parent arm is charged for the
modification's extra atoms, which it was never given. Stereochemistry checks are off, because they
judge a residue against the dictionary of whatever it is *named*, which differs between the arms by
construction.

Every site scored in both arms at every target. All cells are n = 25 structures. 9SDQ has no
shared-atom reference and 9J5P is unpaired, so Q2 rests on six targets.

| target | positions | local lDDT | | | within-residue reconstruction | | |
|---|---|---|---|---|---|---|---|
| | | declared | parent | **Δ** | declared | parent | **Δ** |
| 9S1D | 3 | 0.9106 | 0.9155 | **−0.0049** | 0.9042 | 0.9122 | **−0.0080** |
| 11ZJ | 2 | 0.6488 | 0.6876 | **−0.0388** | 0.6549 | 0.6939 | **−0.0389** |
| 13FN | 1 | 0.4202 | 0.3263 | **+0.0939** | 0.4188 | 0.3266 | **+0.0921** |
| 13FK | 1 | 0.5149 | 0.0913 | **+0.4236** | 0.5090 | 0.0899 | **+0.4190** |
| 9SFQ | 8 × 2 copies | 0.8527 | 0.8680 | **−0.0153** | 0.8507 | 0.8694 | **−0.0188** |
| 9SDF | 8 × 2 copies | 0.8670 | 0.8825 | **−0.0155** | 0.8635 | 0.8840 | **−0.0205** |

Summarised four ways, because the weighting decides the **sign**:

| | local lDDT | within-residue |
|---|---|---|
| mean per target (n = 6) | **+0.0738** | **+0.0708** |
| 95 % CI on that mean | **[−0.113, +0.260]** | **[−0.115, +0.256]** |
| site-weighted (39 sites) | **−0.0017** | — |
| signs across targets | `− − + + − −` | `− − + + − −` |

**Reading.** `README.md` fixes 0.05 per-residue lDDT as the smallest effect worth detecting. The
per-target mean is above it but its confidence interval is five times its width, and the
site-weighted value is **−0.002**, essentially zero. These data neither demonstrate a benefit nor
exclude a harm of the pre-registered size.

**One target decides the mean.** Leave-one-out on the per-target mean:

| dropped | 9S1D | 11ZJ | 13FN | **13FK** | 9SFQ | 9SDF |
|---|---|---|---|---|---|---|
| mean of the rest | +0.090 | +0.096 | +0.070 | **+0.004** | +0.092 | +0.092 |

Removing 13FK takes +0.0738 to **+0.0039**. Removing any other target leaves it between +0.070 and
+0.096. Every one of these intervals spans zero.

13FK's +0.424 is not an outlier structure or a bimodal split: its 25 declared structures run
0.222–0.715 (sd 0.106) and its 25 parent structures 0.081–0.108 (sd 0.007), two fully disjoint
distributions. Something real happens at that residue. What it is cannot be settled here — 13FK's
RNA alignment has **3** sequences but its 386-residue protein partner has **6,033**, so the
protein path cannot be excluded, and the effect is confined to the declared arm (+0.424 at the
site) while global TM and lDDT move by less than 0.03 and in *opposite* directions between the
arms. 13FK is a dimethyltransferase bound to its monomethylated RNA substrate, so `G7M` is the mark
the enzyme itself makes; that is an observation about one target, not a mechanism.

### Splitting the residue: backbone against base

| target | backbone | | | base | | |
|---|---|---|---|---|---|---|
| | declared | parent | **Δ** | declared | parent | **Δ** |
| 9S1D | 0.8769 | 0.9034 | −0.0265 | 0.9420 | 0.9242 | **+0.0177** |
| 11ZJ | 0.6058 | 0.6421 | −0.0363 | 0.7177 | 0.7600 | −0.0423 |
| 13FN | 0.3914 | 0.3403 | +0.0511 | 0.4516 | 0.3102 | **+0.1414** |
| 13FK | 0.5572 | 0.1317 | **+0.4254** | 0.4564 | 0.0443 | **+0.4121** |
| 9SFQ | 0.8459 | 0.8944 | −0.0486 | 0.8573 | 0.8346 | **+0.0227** |
| 9SDF | 0.8541 | 0.9106 | −0.0565 | 0.8765 | 0.8470 | **+0.0295** |
| | | mean | +0.0514 | | mean | **+0.0969** |

The split matters at individual targets. At 9SFQ, 9SDF and 9S1D the backbone goes **down** while
the base goes **up**, so the combined figure averages two opposing effects of comparable size — and
the base is where the modification is. The base column is positive at five of six targets and
carries the larger mean. But both means are dominated by 13FK, and neither column is consistent in
sign across the six.

### Controlling for the fold: difference-in-differences

The canonical residues of the same structures give any residual whole-structure shift directly, so
the site-specific part of Q2 is (modified Δ) − (canonical Δ), both between arms, on the shared-atom
reference:

| target | modified Δ | canonical Δ | **site-specific Δ** |
|---|---|---|---|
| 9S1D | −0.0049 | +0.0165 | **−0.0213** |
| 11ZJ | −0.0388 | −0.0090 | **−0.0297** |
| 13FN | +0.0939 | +0.0036 | **+0.0903** |
| 13FK | +0.4236 | +0.1528 | **+0.2707** |
| 9SFQ | −0.0153 | −0.0013 | **−0.0140** |
| 9SDF | −0.0155 | −0.0011 | **−0.0144** |
| | | **mean** | **+0.0469** (95 % CI −0.077 to +0.171) |

Correcting for the canonical baseline reduces the mean (+0.047 against +0.074) and does not change
the pattern: **four of six targets negative, the interval spans zero, and 13FK supplies most of
what is left.** This is the better of the two estimators and it says the same thing.

---

## Whole-structure agreement, by arm

Both arms predict the same molecule, so before reading anything local it is worth asking whether
the two arms differ *globally*. Everything here is scored against biological assembly 1, the same
reference the local tables use; pLDDT is the model's mean confidence over the structure. All cells
n = 25.

| target | TM declared | TM parent | **ΔTM** | lDDT declared | lDDT parent | pLDDT declared | pLDDT parent |
|---|---|---|---|---|---|---|---|
| 9S1D | 0.9144 | 0.8853 | **+0.0291** | 0.943 | 0.922 | 94.91 | 95.81 |
| 9SDF | 0.8057 | 0.7989 | +0.0068 | 0.881 | 0.880 | 85.45 | 87.65 |
| 9SFQ | 0.7693 | 0.7566 | +0.0127 | 0.849 | 0.864 | 83.76 | 86.40 |
| 13FN | 0.7530 | 0.7351 | +0.0179 | 0.790 | 0.768 | 83.73 | 80.97 |
| 9J5P | 0.7525 | 0.7426 | +0.0099 | 0.870 | 0.869 | 79.59 | 79.55 |
| 9SDQ | 0.5584 | 0.5695 | −0.0111 | 0.513 | 0.524 | 54.49 | 55.15 |
| 11ZJ | 0.4113 | 0.4232 | −0.0119 | 0.798 | 0.796 | 82.55 | 85.26 |
| 13FK | 0.3594 | 0.3379 | +0.0215 | 0.683 | 0.724 | 92.55 | 88.64 |
| 21HP | 0.0571 | 0.0765 | −0.0194 | 0.338 | 0.397 | — | — |
| 21KM | 0.0475 | 0.0260 | +0.0215 | — | — | — | — |

**Globally the two arms are close, and at the targets that matter most for Q2 they are
indistinguishable.** At 9SFQ and 9SDF — which carry 32 of Q2's 39 sites — ΔTM is +0.013 and +0.007
while the local Δ is −0.015 in both; the local figures are not an artefact of one arm folding
worse overall. The largest ΔTM is 9S1D's +0.029, at a target whose local Δ is −0.005.

---

## Secondary: the MSA-free series

The same ten targets, arms and seeds, predicted with **no alignments on any chain** (code revision
`e1a289a`). This was the original condition of the experiment, and it is reported here because it
is what the earlier version of this document was based on and because it bounds how much of the
primary result depends on the alignments.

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

> **Correction to the earlier version of this document.** The confidence intervals previously
> published for the MSA-free Q2 ([−0.079, +0.097] and [−0.072, +0.084]) were computed with
> *t*(df = 4) on *n* = 6 targets. With the correct *t*(df = 5) = 2.571 they are [−0.073, +0.091]
> and [−0.066, +0.078], as given above. The point estimates are unchanged. Every interval in this
> document now uses df = *n* − 1.

---

## Secondary: what the alignments changed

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
the placement of the two tRNA copies relative to the synthetase (C1′ RMSD 18 Å → 3 Å); the earlier
reading of this document's whole-complex lDDT, which moves only 0.79 → 0.85, understates the RNA
improvement because that figure is dominated by the protein. 9SDQ improves by 0.42 TM and still
fails the fold gate at 27 Å.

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

The qualitative answer to Q1 is the same in both conditions — a deficit that is real, consistently
signed, mostly positional, and small where the fold is good. The alignments make the "small where
the fold is good" part much sharper, because they move 9SFQ and 9SDF from a 0.68–0.70 canonical
baseline to 0.85–0.87, where the modified sites track the canonical ones almost exactly. The
answer to Q2 is "not established" in both.

A ceiling effect is the obvious alternative reading of the shrinking deficits at 9SFQ and 9SDF: at
a canonical lDDT of 0.85 there is less room for a negative delta than at 0.68. It cannot be
separated from a genuine improvement with these data.

---

## Guarantees behind these numbers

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
Q1 was run on both channels and the conclusions agree, as Table 1's two Δ columns show.

**Realised sample size is recorded, not assumed.** Every cell in Tables 1 and 2 is n = 25 in both
conditions; the 40 target × condition × arm cells of the global table all hold exactly 25
structures. No structure was dropped for an OST failure or a chain-mapping failure. The only
non-OK metric anywhere is 21KM's `lddt_ost`, `TOOL_FAILURE` on all 100 of its rows, because its
reference has four modelled residues.

**The two conditions are scored identically.** Re-scoring the MSA-free runs under the current
revision reproduces the previously published Q2 table to four decimals (9S1D +0.0004, 11ZJ −0.0268,
13FN +0.0417, 13FK +0.1470, 9SFQ −0.0748, 9SDF −0.0337), so the comparison is not confounded by a
change in the scoring path.

**Alignment depth is recorded per chain**, written by each prediction job to
`latest/msa_depths.txt` and reproducible locally with `scripts/msa_depth_report.py`: 34 chains, 0
without an alignment file, 5 query-only.

---

## What this experiment does not measure

- **The modification's own atoms.** Both Q2 measures are restricted to atoms the parent also has,
  so the extra atoms — the only thing declaring can add — are scored in neither table. The
  pre-registered within-`declared` placement endpoint for those atoms was not run.
- **Whether 13FK's effect is chemical or protein-driven.** The decisive arm — 13FK declared with
  the protein alignment but no RNA alignment — was not run.
- **Memorisation** of near-duplicate tRNA/rRNA families from training.
- **Templates-on**, the deployed configuration.
- **The full training-time alignment stack**: NCBI `nt` was omitted from the rMSA search.
- Base RMSD, glycosidic χ, sugar pucker and DSSR base-pair agreement, all pre-registered as
  secondary endpoints.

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

### A note on `runs/`

Six directories named `modnt_<target>_sham` survive from a superseded series. The `sham` arm
declared each modification at a **shifted position** — a scrambled-position control. Those runs
were produced under code `0d3e76c+dirty` and scored against the asymmetric unit, not biological
assembly 1, and they are excluded from every table in this document. `score_sweep.py`'s run-name
regex accepts only `declared` and `parent`, so they are skipped automatically and the skip is
logged.
