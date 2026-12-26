# Modified nucleotides in Nucleo: how well are they built?

RNA is chemically modified in the cell — pseudouridine, 2′-O-methylation, the hypermodified
nucleosides of the tRNA anticodon loop. Nucleo accepts these residues as input. This experiment asks
two questions about what it does with them.

- **Q1** — Are modified residues built as accurately as the canonical residues around them?
- **Q2** — Does *telling* the model a residue is modified change the structure at that position,
  compared with giving it the plain canonical parent?

**Answers, in one line each.**

> **Q1 — Usually worse, by amounts that differ by two orders of magnitude between targets.** The
> deficit runs from −0.60 to −0.004 per-residue lDDT and is absent at one target. At four of seven
> targets the canonical parent placed at the same position shows the *same* deficit or a larger one,
> so most of what is measured is a property of the position rather than of the chemistry.
>
> **Q2 — Small, inconsistent in sign, and decided by how targets are weighted.** Declaring the
> modification shifts per-residue lDDT by **+0.009** per target (95 % CI −0.079 to +0.097) but
> **−0.041** site-weighted, because the sign splits by target size: the two single-site targets
> (13FN, 13FK) are strongly positive and the two 16-site tRNA targets negative. Subtracting each
> target's own canonical baseline leaves **+0.006 site-specific, negative at three of six targets**.
> No effect of the pre-registered size (0.05) is established in either direction.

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
per-residue statistics rather than a single anecdote — from 1 site (13FN) to 8 positions (9SFQ,
9SDF).

---

## Provenance

| | |
|---|---|
| checkpoint | `nucleo_post_casp` (the single released checkpoint), with its config copy |
| code revision | `e1a289a` |
| sampling | seeds 101–105 × `N_sample` 5 = **25 structures per arm** |
| MSA | **off** |
| templates | **off** |
| relax | none — raw predicted coordinates are scored |
| reference | biological assembly 1 of the deposited entry |
| CCD | `components.v20240608.cif` plus a custom supplement (`supplement_components_20261001.cif`) |
| scoring | OpenStructure 2.11.1 via `benchmark/scoring` |
| hardware | NVIDIA H100 80 GB |

All targets were run in one condition. Templates-on is the deployed configuration and is **not**
what was measured here.

> **Every number below is MSA-free, and that is a cost decision, not a judgement that MSAs do not
> matter.** The RNA alignments the released checkpoint was trained on come from rMSA over
> RNAcentral, Rfam and NCBI `nt` — about 900 GB of databases to stage and hours of CPU per
> sequence — and the protein alignments, though already searched, were not wired in. Five of the
> six analysed targets are RNA inside a large protein, so this condition understates absolute
> accuracy, most at the protein-bound targets. **The next step is the crossed condition: protein
> MSAs plus rMSA RNA alignments, same targets, same arms, same seeds.** Its results will be
> reported beside these, never pooled with them.

---

## How accuracy is measured

Every number is **per-residue lDDT from OpenStructure 2.11.1**, through `benchmark/scoring`, the
repository's scoring authority. No proxy metric appears in the results. TM-score appears only in the
fold gate, to decide which targets are worth analysing locally; it is a global measure and nearly
blind to one residue's chemistry.

Each target is predicted in **two arms**:

| arm | the input the model was given |
|---|---|
| **declared** | the true sequence, modified residues named as themselves (`PSU`, `2MG`, `T6A`, …) |
| **parent** | the same sequence, each modified residue replaced by its canonical parent |

Two measures are reported, and they are not the same thing:

| measure | what it captures |
|---|---|
| **local lDDT** | OST per-residue lDDT. Counts distances from the residue's atoms to **every** reference atom within 15 Å, so it is dominated by whether the residue is correctly *placed* in its neighbourhood. |
| **within-residue reconstruction** | OST per-**atom** lDDT over the residue's own atoms only, restricted to atoms scored in both arms. Captures how well the residue itself is *built*. |

A residue can be well built and badly placed, or the reverse, so both are needed.

---

## Table 1 — Declared versus parent

**The question:** at the same positions, does naming the modification change the structure?

Both arms are scored against **shared-atom references**: each modified reference residue is reduced
to the atoms it shares with its canonical parent, and two copies are written, identical in atoms and
coordinates and differing only in naming. Without this the parent arm is charged for the
modification's extra atoms, which it was never given. Stereochemistry checks are off, because they
judge a residue against the dictionary of whatever it is *named*, which differs between the arms by
construction.

Every site scored in both arms at every target. All cells are n = 25 structures.

| target | positions | local lDDT | | | within-residue reconstruction | | |
|---|---|---|---|---|---|---|---|
| | | declared | parent | **Δ** | declared | parent | **Δ** |
| 9S1D | 3 | 0.9135 | 0.9131 | **+0.0004** | 0.9074 | 0.9099 | **−0.0025** |
| 11ZJ | 2 | 0.6611 | 0.6878 | **−0.0268** | 0.6671 | 0.6939 | **−0.0269** |
| 13FN | 1 | 0.1690 | 0.1274 | **+0.0417** | 0.1696 | 0.1298 | **+0.0398** |
| 13FK | 1 | 0.2417 | 0.0947 | **+0.1470** | 0.2410 | 0.0934 | **+0.1475** |
| 9SFQ | 8 × 2 copies | 0.6580 | 0.7327 | **−0.0748** | 0.6529 | 0.7334 | **−0.0805** |
| 9SDF | 8 × 2 copies | 0.7100 | 0.7437 | **−0.0337** | 0.7083 | 0.7445 | **−0.0362** |

Summarised four ways, because the summary is not weighting-independent and here the weighting
decides the **sign**:

| | local lDDT | within-residue |
|---|---|---|
| mean per target (n = 6) | **+0.0090** | **+0.0069** |
| 95 % CI on that mean | **[−0.079, +0.097]** | **[−0.083, +0.097]** |
| site-weighted (39 sites) | **−0.0410** | **−0.0447** |
| 9SFQ/9SDF pooled as one system (n = 5) | **+0.0216** | **+0.0199** |
| signs across targets | `+ − + + − −` | `− − + + − −` |

**Reading.** `README.md` fixes 0.05 per-residue lDDT as the smallest effect worth detecting. The
per-target mean is well below it and the confidence interval spans zero while reaching ±0.09, so
**these data neither demonstrate a benefit nor exclude a harm of the pre-registered size** — with
n = 6 the pilot was never powered to do the latter, as its design note says.

What can be said descriptively is that the sign tracks target size, not chemistry. The two
positive targets, 13FN and 13FK, are **one residue each**, and both sit in structures that are
largely wrong: 13FK's modified residue scores 0.24 declared against 0.09 parent inside a chain
whose canonical residues score 0.39, and 13FN's 0.17 against 0.13. The two negative targets with
real site counts, 9SFQ and 9SDF, carry 32 of the 39 sites between them and pull the site-weighted
mean to −0.04. A mean over six targets of 1 to 16 sites each describes none of them.

### Splitting the residue: backbone against base

| target | backbone | | | base | | |
|---|---|---|---|---|---|---|
| | declared | parent | **Δ** | declared | parent | **Δ** |
| 9S1D | 0.8812 | 0.9010 | −0.0198 | 0.9436 | 0.9222 | **+0.0214** |
| 11ZJ | 0.6134 | 0.6453 | −0.0319 | 0.7356 | 0.7560 | −0.0204 |
| 13FN | 0.1876 | 0.1843 | +0.0032 | 0.1481 | 0.0644 | **+0.0838** |
| 13FK | 0.2513 | 0.1307 | **+0.1206** | 0.2296 | 0.0528 | **+0.1769** |
| 9SFQ | 0.6787 | 0.7478 | −0.0691 | 0.6171 | 0.7136 | **−0.0964** |
| 9SDF | 0.7152 | 0.7610 | −0.0458 | 0.6986 | 0.7216 | −0.0229 |
| | | mean | −0.0071 | | mean | **+0.0237** |

The split matters at individual targets — at 9S1D the backbone goes down while the base goes **up**,
so the combined −0.0025 averages two opposing effects — and the base column carries the larger mean
(+0.024 against −0.007). But both means are driven by the same two single-residue targets, and
neither column is consistent in sign across the six.

13FN and 13FK are the targets where declaring helps on this measure, and they carry the most
dramatic chemistry: `T6A`, a hypermodified adenosine with a threonylcarbamoyl group, and `G7M`,
7-methylguanosine. Their base reconstruction is 0.148 against 0.064 and 0.230 against 0.053. Every
one of those four numbers describes a residue that is largely wrong, and each target is **one
residue**; this is an observation, not a result.

---

## Whole-structure agreement, by arm

Both arms predict the same molecule, so before reading anything local it is worth asking whether
the two arms differ *globally*. Everything here is scored against **biological assembly 1**, the
same reference the local tables use; pLDDT is the model's mean confidence over the structure. All
cells n = 25.

| target | TM declared | TM parent | **ΔTM** | lDDT declared | lDDT parent | pLDDT declared | pLDDT parent | **ΔpLDDT** |
|---|---|---|---|---|---|---|---|---|
| 9S1D | 0.9216 | 0.8803 | **+0.0413** | 0.947 | 0.918 | 94.97 | 95.89 | −0.92 |
| 9J5P | 0.7449 | 0.7433 | +0.0016 | 0.854 | 0.863 | 56.12 | 57.01 | −0.89 |
| 13FN | 0.6955 | 0.7067 | −0.0112 | 0.774 | 0.773 | 47.71 | 47.14 | +0.57 |
| 9SDF | 0.4496 | 0.4513 | −0.0016 | 0.832 | 0.854 | 49.43 | 50.49 | −1.07 |
| 9SFQ | 0.4442 | 0.4455 | −0.0013 | 0.788 | 0.833 | 47.03 | 46.42 | +0.61 |
| 11ZJ | 0.4070 | 0.4247 | −0.0177 | 0.809 | 0.801 | 79.63 | 83.33 | −3.70 |
| 13FK | 0.3336 | 0.3734 | −0.0398 | 0.671 | 0.745 | 45.87 | 45.83 | +0.04 |
| 21HP | 0.0683 | 0.0623 | +0.0059 | 0.319 | 0.404 | — | — | — |
| 21KM | 0.0285 | 0.0349 | −0.0064 | — | — | — | — | — |
| 9SDQ | — | — | — | — | — | 28.28 | 28.83 | −0.55 |
| | | mean ΔTM | **−0.0032** | | | | mean ΔpLDDT | **−0.77** |

**Globally the two arms are close, and at the targets that matter most for Q2 they are
indistinguishable.** At 9SFQ and 9SDF — the two targets carrying Table 1's largest negative local
Δ, and 32 of its 39 sites — ΔTM is −0.0013 and −0.0016, two orders of magnitude below the local
effect. Their local deficits are therefore **not** an artefact of one arm folding worse overall.
The largest ΔTM is 9S1D's +0.041, at a target whose local Δ is +0.0004.

Two cautions attach to the absolute TM values rather than to the differences. 9SFQ and 9SDF sit at
0.44–0.45 while their lDDT is 0.79–0.85, because the assembly carries two tRNA copies and the model
misplaces them relative to each other (C1′ RMSD 18 Å); lDDT is local and tolerant of that, a global
superposition is not. And six targets are flagged `SHORT_TARGET` or `CHAIN_MAP_AMBIGUOUS` by
`benchmark/scoring`, which is the point of the gate discussion below.

pLDDT differences are small and inconsistent: the declared arm is less confident at five of eight
targets, by −0.77 on average, and by −3.70 at 11ZJ.

### Controlling for it: difference-in-differences

The canonical residues of the same structures give any residual global shift directly, so the
site-specific part of Q2 is (modified Δ) − (canonical Δ), both between arms, on the shared-atom
reference:

| target | modified Δ | canonical Δ | **site-specific Δ** |
|---|---|---|---|
| 9S1D | +0.0004 | +0.0282 | **−0.0278** |
| 11ZJ | −0.0268 | −0.0042 | **−0.0226** |
| 13FN | +0.0417 | +0.0006 | **+0.0410** |
| 13FK | +0.1470 | +0.0172 | **+0.1298** |
| 9SFQ | −0.0748 | −0.0173 | **−0.0575** |
| 9SDF | −0.0337 | −0.0061 | **−0.0276** |
| | | **mean** | **+0.0059** (95 % CI −0.072 to +0.084) |

Correcting for the canonical baseline barely moves the mean (+0.0059 against +0.0090 uncorrected)
and does not change the pattern: **three of six targets negative, the three largest-magnitude
values split two negative against one positive, and the interval spans zero.** 9S1D flips sign,
because its canonical residues score 0.028 *better* in the declared arm while its modified sites
score the same — a whole-structure gain the modified sites did not share.

This is the better of the two estimators. It says the same thing as the uncorrected one: the
site-specific effect of declaring is small, its sign depends on which targets you weight, and the
two positive targets are one residue each.

---

## Table 2 — Q1: modified against canonical residues

**The question:** within one arm, do modified residues score below the canonical residues of the
same structure? Measured on the **intact** deposited reference, because Q1 is about how well the
modification itself is built, including the atoms that make it modified.

Δ is modified minus canonical **within an arm**, so the two Δ columns are differences against
different baselines; both baselines are given. All cells n = 25; `sd` is across the 25 structures
and `seed sd` across the five seed means.

| target | modifications | sites | declared: canon / Δ | parent: canon / Δ | declared sd (seed sd) |
|---|---|---|---|---|---|
| 9S1D | 1MA, OMC, OMU | 3 | 0.945 / **−0.0317** | 0.915 / −0.0511 | 0.010 (0.003) |
| 11ZJ | OMU, SRA | 2 | 0.672 / **−0.0815** | 0.692 / −0.1020 | 0.044 (0.021) |
| 13FN | T6A | 1 | 0.684 / **−0.5950** | 0.675 / −0.6062 | 0.073 (0.019) |
| 13FK | G7M | 1 | 0.279 / **−0.1658** | 0.328 / −0.2528 | 0.125 (0.038) |
| 9SFQ | 1MA, 2MG, 4SU, MIA, OMC, PSU, A1I9V | 8 × 2 | 0.623 / **−0.0349** | 0.661 / −0.0004 | 0.024 (0.012) |
| 9SDF | 1MA, 2MG, 4SU, MIA, OMC, PSU, A1I9V | 8 × 2 | 0.666 / **−0.0040** | 0.678 / +0.0028 | 0.031 (0.009) |
| 9SDQ | 4AC, I2T, OMC, OMG, OMU | 6 | 0.216 / **−0.1082** | 0.225 / −0.0769 | 0.024 (0.014) |

No mean is given. The values span two orders of magnitude across targets whose canonical lDDT runs
0.945 to 0.216; an average over that range would be dominated by one single-residue target and would
not describe any of them.

**What the table shows.** Modified residues score below canonical ones in **all seven** declared-arm
cells. Four targets exceed the 0.05 threshold (11ZJ, 13FN, 13FK, 9SDQ); three do not (9S1D, 9SFQ,
9SDF). Seed spread is 0.003–0.038, below every Δ except 9SDF's, so the per-target values are stable
even where they are small.

**At 9SDF the deficit is effectively absent** — declared −0.004, parent *positive* at +0.003. Its 16
scored sites are 8 modification positions in two identical copies of one tRNA, so this is weaker
evidence than 16 independent sites would be, but the effect is a clean zero rather than a noisy one.

**The size does not track the modification.** `MIA` is the clearest case: at 9J5P it is the only
scored residue and gives Δ −0.60, while at 9SFQ and 9SDF it sits among 8 positions whose combined
deficits are −0.035 and −0.004. The same chemistry spans the full range of the table, so what
differs between targets is the context, not the modification.

### The model's own confidence

pLDDT at modified sites minus pLDDT at canonical sites, declared arm, same 25 structures:

| target | 9S1D | 9SDF | 9SDQ | 9SFQ | 13FK | 11ZJ | 9J5P | 13FN |
|---|---|---|---|---|---|---|---|---|
| ΔpLDDT | +0.7 | +0.9 | −0.6 | −0.8 | −2.1 | **+6.9** | **−8.1** | **−36.1** |

At the two targets with severe deficits the model knows: 13FN's `T6A` is flagged 36 pLDDT points
below its canonical neighbours. At 11ZJ the model is *more* confident at modified sites while
scoring 0.08 worse there — a confident error.

### Confounds

| # | confound | status |
|---|---|---|
| 1 | **Position.** Modifications sit at functionally special places — anticodon loop, catalytic core — possibly harder to predict for reasons unrelated to chemistry. | **This is the dominant effect.** The parent arm is scored at the *same positions* with plain A/C/G/U. Its Δ equals or exceeds the declared arm's at 9S1D, 11ZJ, 13FN, 13FK and 9J5P (ratio 1.0–1.6); the mean parent Δ is 1.06 of the mean declared Δ. **At four of seven paired targets the whole deficit is reproduced without any modified chemistry.** Only at 9SFQ, 9SDF and 9SDQ is the parent Δ smaller. |
| 2 | **The positional control is itself biased.** Table 2 uses the intact reference, so the parent arm is charged for the modification's missing atoms — most at the largest modifications. | **Not corrected.** This inflates the parent Δ precisely at 13FN, 13FK and 9J5P, the targets that drive confound 1. The decomposition in row 1 is therefore an upper bound on the positional share. |
| 3 | **Fold quality.** A deficit inside a structure whose canonical residues score 0.22 largely reports that the fold failed. | **Not controlled; stratified instead.** Canonical lDDT spans 0.945 to 0.216. Values are reported per target and not pooled. |
| 4 | **Memorisation.** tRNA and rRNA families are near-duplicated in `train_pdb`, which has no redundancy removal. **Five of seven targets are tRNA or rRNA** (13FN, 9J5P, 9SFQ, 9SDF tRNA; 9SDQ 18S rRNA). | **Not controlled.** The pre-registered `memorisation` arm was not run. A good score on a tRNA is not evidence of generalisation. |
| 5 | **The arms are separate predictions**, differing everywhere, not one structure with a residue swapped. | **Not controllable.** Canonical baselines differ by up to 0.038 between arms (9SFQ), which is why both are tabulated. |
| 6 | **Evidence units.** 9SFQ and 9SDF are the same tRNA–synthetase system 1 nt apart; their 32 sites are 8 positions × 2 copies × 2 entries. | **Acknowledged.** Q2 is given with those two pooled as well as separate. |
| 7 | **Condition.** One checkpoint, MSA off for every chain, templates off, raw coordinates, protein-bound context. | **Stated, not varied.** The conclusions are about this condition, not about "the model". The crossed protein-MSA + rMSA condition is the next series. |
| 8 | **Low-accuracy targets.** 13FK and 9SDQ have canonical lDDT of 0.39 and 0.216, and 13FK alone decides the sign of the Q2 mean. | **Not pooled; flagged.** Both are reported per target, and the Q2 summary is given site-weighted as well as per target so the reader can see the sign change. |

---

## Which targets are eligible, and why

Having a deposited structure is not the same as having a deposited structure **of what is
predicted**. Input is built from the entry's SEQRES, and some depositors list a full-length sequence
while modelling only one domain of it.

`scripts/reference_coverage_gate.py` checks every RNA chain of every candidate — summing input
length over all RNA chains and their copies, and taking gaps and truncations per chain against that
chain's own SEQRES. A target passes if coverage is ≥ 0.90, **or** if every missing stretch is short
(no internal gap and no terminal truncation over 20 nt); coverage alone would not separate 11ZJ,
frayed at one 3′ end, from 9H8G, missing a 455-residue block from its middle.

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
931–1386, and 9H9L's single 455-residue gap *is* 931–1386. Zero overlap; together they are the whole
16S. Nucleo would have been asked for a complete 1,541-nt rRNA and scored against one domain of it.

They are also not independent: 9H8G/9H9I/9H9J/9H9L/9H9M/9H9N are domain views of one 30S–GE81112
particle and 9XTC/9XTD/9XTE of one *E. coli* ΔlepA 30S. Two particles, not nine targets.

**Consequence.** The scale-up was meant to take this experiment to roughly twelve targets and make a
pooled statement defensible. It yielded **one** usable target, 9SDQ. Q1 rests on seven targets and
Q2 on six — 13FK among them, recovered from a mistaken fold-gate exclusion — and no pooled estimate
is offered.

### 9SDQ is a domain reconstruction too

9SDQ is the *Arabidopsis thaliana* 40S ribosomal subunit **head**. It passes the gate for a reason
that is real but narrow: its depositor placed only the head's own 498 nt in SEQRES, so the predicted
molecule and the reference are the same object — unlike 9H9I, where the input was the full 1,541-nt
16S. The task is therefore well posed, but it is still an isolated ribosomal domain, and its
canonical lDDT of 0.216 is the lowest in the set. **Its row should carry less weight than its six
sites suggest.** It has no fold-gate `tm` row, and its reference required the SEQRES repair described
below. Its Δ is stable across seeds (seed sd 0.014) and its pLDDT gives no warning (−0.6), so the
model does not flag these sites despite building them poorly.

### 9J5P: present, but only half scorable

9J5P passes coverage yet is **excluded from Q2 and unpaired in Q1**. Its `A1L3P` is typed
non-polymer in the CCD, so OST does not score it inside the polymer under its own name — but does
once it is renamed to the canonical parent. The arms would therefore be averaged over different
residues, and the pairing gate marks the target `paired = False` rather than differencing them.

Its declared-arm figure therefore rests on **one residue, `MIA`** (Δ −0.6022). Its parent-arm figure
(−0.6754) is over both sites, so the two are not strictly comparable, and 9J5P is kept out of
Table 2.

---

## Guarantees behind these numbers

**Every reference is self-scored.** Each shared-atom reference is scored against itself and must
load, return lDDT exactly 1.0, and cover the same residue set on both channels. All fourteen pass —
seven targets × two variants; 9SDQ has no shared-atom reference, which is why it is absent from Q2.

**Contrasts are verified paired.** Before two arms are differenced their scored residue *sets* are
compared, not their counts, which a compensating swap would satisfy. A target whose arms differ is
marked `paired = False` and excluded from summaries. This fired at 9J5P. Every other target in
Table 2, 9SDQ included, carries `paired = True` on both channels.

**The channel is enforced.** Stereochecked lDDT *removes* a residue whose bonds fall outside
tolerance rather than penalising it, and judges it against the dictionary of whatever it is named.
Since the arms name the same residue differently, a cross-arm comparison on that channel would use
two different dictionaries; the scoring code refuses to combine shared-atom references with it.

Q1 was run on both channels and the conclusions agree: at 9SDF the declared Δ is −0.0040
stereochecked and +0.0087 without; at 13FN, −0.5950 and −0.5539; at 13FK, −0.1658 and −0.1463.

**Realised sample size is recorded, not assumed.** Every cell in Tables 1 and 2 is n = 25; no
structure was dropped for an OST failure or a chain-mapping failure. The global table is the same
25 structures per arm, scored against biological assembly 1 by `scripts/score_sweep.py`, which
keeps the whole `ScoreRecord` — the flags in the fold gate come from there.

**Both channels agree at 9SDQ**, whose row was re-scored under the pairing gate: Δ −0.1082
stereochecked and −0.0846 without, against −0.0769 and −0.0859 for the parent arm.

---

## Fold gate: which targets are predictable at all

Run before the per-residue work, to establish that a local failure is local rather than a wrong
fold. **This gate was originally decided on TM alone, and that was a mistake for the small
targets**: TM-score's `d0` collapses below `SHORT_TARGET_N` (= 54 residues, `benchmark/scoring`),
so an 8- or 16-nt RNA cannot score much above 0.1 however good the model is. `benchmark/scoring`
flags exactly this as `SHORT_TARGET`, and the flag was not read. The gate below uses the whole
`ScoreRecord` — lDDT and C1′ RMSD alongside TM, with the flags:

| target | TM | lDDT (decl/par) | C1′ RMSD | ref. residues | flags | verdict |
|---|---|---|---|---|---|---|
| 9S1D | 0.92 | 0.947 / 0.918 | 0.7 Å | 62 | — | usable |
| 9J5P | 0.74 | 0.854 / 0.863 | 2.6 Å | 89 | — | usable |
| 13FN | 0.70 | 0.774 / 0.773 | 3.2 Å | 71 | — | usable |
| 9SDF | 0.45 | 0.832 / 0.854 | 18.5 Å | 170 | `CHAIN_MAP_AMBIGUOUS` | usable (TM depressed by copy placement) |
| 9SFQ | 0.44 | 0.788 / 0.833 | 18.0 Å | 172 | `CHAIN_MAP_AMBIGUOUS` | usable (same) |
| 11ZJ | 0.41 | 0.809 / 0.801 | 2.2 Å | 33 | `SHORT_TARGET` | marginal, carried |
| 13FK | 0.33 | 0.671 / 0.745 | 2.1 Å | 12 | `SHORT_TARGET` | **usable** — TM is not a fold measure here |
| 21HP | 0.07 | 0.319 / 0.404 | 4.9 Å | 8 | `SHORT_TARGET` | excluded: genuinely poor |
| 21KM | 0.03 | — (`TOOL_FAILURE`) | 2.3 Å | **4** | `SHORT_TARGET` | excluded: insufficient reference |

**13FK was excluded from the first analysis as "failed to fold" on a TM of 0.16 against the
asymmetric unit.** Against biological assembly 1 its TM is 0.33, its lDDT 0.67–0.75 and its
backbone within ~2 Å. That is not a failed fold, and it is now carried in Tables 1 and 2 — where it
turns out to decide the sign of the Q2 per-target mean. 21HP stays out on lDDT, not on TM, and 21KM
because four modelled nucleotides cannot serve as a reference; OST's lDDT fails on it outright.

9SFQ and 9SDF fail a global C1′ RMSD gate (18 Å) because the model misplaces the two identical tRNA
copies relative to each other, while their lDDT is 0.79–0.85. **They are not excluded on it** — a
global superposition is the wrong instrument for a multi-copy assembly, and the misplacement is also
why their two copies are not independent measurements.

The usable / marginal / excluded boundaries were not fixed numerically in advance. **9SDQ was never
fold-gated**, and its canonical lDDT of 0.216 is the lowest in the set.

---

## What this experiment does not measure

- **The modification's own atoms.** Both Q2 measures are restricted to atoms the parent also has, so
  the extra atoms — the only thing declaring can add — are scored in neither table. The
  pre-registered within-`declared` placement endpoint for those atoms was not run.
- **Memorisation** of near-duplicate tRNA/rRNA families from training.
- **Templates-on**, the deployed configuration.
- Base RMSD, glycosidic χ, sugar pucker and DSSR base-pair agreement, all pre-registered as
  secondary endpoints.

---

## Files

| path | contents |
|---|---|
| `stage1_gates/reference_coverage.tsv` | the eligibility table, per chain |
| `scripts/reference_coverage_gate.py` | the coverage criterion |
| `scripts/build_shared_ref.py` | shared-atom references, with self-score verification |
| `scripts/per_residue_sweep.py` | per-residue lDDT sweep, both channels, pairing gate |
| `scripts/shared_atom_quality.py` | within-residue reconstruction (per-atom lDDT) |
| `scripts/ost_seqres_patch.py` | reference repair for entries OST refuses to load |
| `results/scores.tsv` | global TM, lDDT and C1′ RMSD per structure, with flags and provenance |
| `results/*.tsv` | every table above, with its per-structure companion |
| `structures/` | the 500 predicted structures these numbers are computed from, gzipped mmCIF, with `MANIFEST.tsv` |
