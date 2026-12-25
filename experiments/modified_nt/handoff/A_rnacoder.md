# Thread A — the shape oracle, and whether the RNAcoder skill should exist

Read `CONTEXT.md` first. This file is the task.

**Current verdict: the gate FAILED. Do not build the skill until §3 is resolved.**

---

## 1. The goal, as set

Use RNAcoder's modification-aware latent space to rectify the atomic coordinates of
modified nucleotides in Nucleo's `declared` predictions, and measure whether it improves
local accuracy. If validated, ship it as an agentic skill
`agentic/skills/modification-screen-and-steer/`, modelled on
`agentic/skills/motif-screen-and-steer/`. End state: per-residue metrics for modified
nucleotides in three settings — `parent`, `declared`, `declared + RNAcoder`.

Full design: `../PROPOSAL_rnacoder_steer.md`.

---

## 2. RNAcoder: the facts that matter

Repo `/Users/wissam/RNAcoder`, conda env `rnacoder` (already exists locally).
Checkpoints: `checkpoints/residues/gs_v2_res_eq_5A_lat32/{best.pt,encoder_best.pt}`.

Stored config, read from the checkpoint:

```
encoder_type equiformerv3   latent_dim 32   n_residues 1   predict_residue_types True
n_atom_basis 32   num_enc_layers 3   d_model 128   nhead 4
```

- **One token per residue, from its heavy atoms alone.** Local, context-free.
- **The decoder has four heads**: `coord_head` (→ 37×3), `atom_type_head` (→ 37×41),
  `residue_head` (→ 5) and `modified_residue_head` (→ **19**).
- **`MODIFIED_RESIDUE_NAMES`** (`src/RNAcoder/constants/atom_types.py`) holds those 19:
  `1MA 2MA A2M MA6 6MZ 1MG 2MG 7MG G7M OMG I H2U PSU 2MU 4SU 5MU OMU 5MC OMC`.
- **The encoder handles ANY modification**, catalogued or not. Per the `nt_types` parameter
  documented in `src/RNAcoder/dataset/residue_pair_dataset.py`: `nt_types="all"` admits
  residues with no RNATOM37 entry as a graph-only representation, usable for inference with
  the equivariant encoder. Only the 19-way *head* is limited.
- **Decoding is NOT general.** Uncatalogued codes "have no atom37 slot layout, so
  `coords`/`atom_mask`/`atom_types` are all-empty placeholders". `coord_head` emits a 37-slot
  tensor, so `z → coordinates` works only for catalogued types. Steering cannot go through
  the decoder for T6A or MIA.
- **The pooled output is invariant to rotation and translation.** `EquiformerV3Encoder`
  pools only `x_scalar`, the per-atom l=0 channel. Consequence: the six rigid degrees of
  freedom have exactly zero gradient, so any latent objective can reshape a residue
  internally but **can never move it**.

Our 19 distinct codes: inside the head — `1MA 2MG 4SU 5MC G7M MA6 OMC OMG OMU PSU`;
outside — `4AC 4OC A1I9V A1L3P I2T MIA SRA T6A UR3`. T6A (13FN) and MIA (9J5P), the two
catastrophic cases, are outside, which is why the latent target was to be an empirical
centroid rather than the classifier.

---

## 3. The gate, and why it failed

Because the latent is rigid-motion invariant, the most any such method can buy is the lDDT
difference between Nucleo's residue and one with **perfect internal geometry at Nucleo's
placement**. `scripts/shape_oracle.py` measures exactly that, with no GPU and no RNAcoder:

- `shape` — reference residue's base and modification, Kabsch-superposed onto the predicted
  residue on backbone+sugar anchors, grafted in place of the predicted base. **The ceiling.**
- `place` — the complementary graft.

Run as job 390395 (`--export=ALL,ORACLE=1,PERARM=3,TARGETS="9s1d 11zj 13fn"`):

```
target    n  declared     shape     place  headroom      sd  verdict
9s1d      3    0.9147    0.9040    0.0672   -0.0107  0.0080  inside noise
        ns     0.9147    0.9040    0.0779   -0.0107
11zj      3    0.5423    0.3293    0.0000   -0.2130  0.1122  inside noise
        ns     0.6713    0.6398    0.0405   -0.0315
```

**Headroom is zero or negative on both targets and both lDDT channels.** Nucleo's internal
geometry at modified residues is already as good as the deposited geometry, given where it
puts the residue. The deficit is *positional*, and a placement-blind method has no room.

### Before accepting that, three things must be checked

1. **13FN aborted** — `chain A maps to T with only 0.32 name agreement; ABORTING`. The
   assertion did its job, but 13FN is the target with the largest deficit (−0.595) and the
   bulkiest modification (T6A), so it is the single most informative case and is **missing
   from the gate**. Fix the chain mapping (the reference chain is named `T`) and re-run.
2. **`place` is uninformative by construction.** Moving one residue to the reference frame
   while its neighbours stay at predicted positions puts it 25–37 Å from its own covalent
   partners, so lDDT collapses to ~0 for a reason that carries no information. The placement
   component needs a different construction — superimpose the whole local neighbourhood, not
   one residue. Until then there is no measured placement component, only the inference that
   it dominates because `shape` buys nothing.
3. **n = 3 structures, 2 targets.** Thin. Re-run at `PERARM=25` across all scored targets,
   including 9SFQ's 16 sites, before treating the gate as final.

### History, so the numbers are not re-derived

The first oracle run (389932) reported `shape 0.28–0.60` against `declared 0.92` — impossible
for an upper bound. Cause: grafting a *whole* residue moved its O3′ and P while neighbours
kept Nucleo's coordinates, breaking the covalent links; stereochecked lDDT then **removed**
the residue and it returned as exactly `0.000`. Ruled out first: file rewriting (round-trip
gives 0.932 → 0.932 → 0.932) and residue correspondence (name agreement 1.000, post-Kabsch
fit 0.79–0.85 Å). Fixed by anchoring on backbone+sugar and grafting only the base. This is
also a live warning for the RNAcoder arm itself: **a rectified residue failing stereochecks
would vanish from the mean rather than count against it**, biasing any improvement upward
exactly where the method fails.

---

## 4. If the gate passes after §3, these must be fixed before building anything

The proposal in its current form would produce an uninterpretable result. Required changes:

1. **Score the steering contrast against the INTACT reference.** `declared` and
   `declared+RNAcoder` have identical atom composition; shared-atom references strip the
   modification atoms the hypothesis is about. Shared-atom refs are for `declared` vs
   `parent` only.
2. **The detector is near-circular as specified.** Nucleo instantiates the atom *set* from the
   CCD and predicts only coordinates, so composition is fixed and the encoder sees geometry
   alone — Mahalanobis distance to a centroid measures conformational deviation, not "is this
   built like that modification". RNAcoder's own `ATOMS_TO_NT_TYPE` recovers the code from a
   frozenset of atom names with no network at all. For 18 of 19 codes the detection question
   has an a-priori answer. **PSU is the exception** and the one genuinely non-circular case:
   composition-identical to U, differing only in connectivity and geometry, and absent from
   that lookup.
3. **Prove `d(z0, c_code)` is monotone in internal RMSD-to-reference** on held-out deposited
   residues *and* on existing declared predictions. If latent distance does not track real
   error, minimising it steers toward something unrelated to accuracy. **Stop if this fails.**
4. **Centroid validation by classifier agreement is self-consistency only** — the 19-way head
   is an MLP on the same `z` trained on the same corpus, and it only covers the 10 codes that
   do not need a centroid. Use leave-one-cluster-out nearest-centroid over all 19 with a
   confusion matrix, benchmarked against the composition-only baseline (which will be ~perfect
   and therefore sets the bar).
5. **Missing controls**, in order of how much they would change the conclusion:
   - **`λ_latent = 0`** (geometry restraints + anchor only). Idealising a diffusion model's
     slightly non-ideal residue toward the CCD ideal is itself an accuracy intervention and is
     much of what relax does. This is the control most likely to explain any positive result.
   - **Matched-norm random direction** — wrong-centroid is a chemically structured direction
     and does not isolate "moving at all". Define degradation against this null, not zero.
   - **Homologous-graft baseline** — for rare codes the PDB examples are overwhelmingly tRNAs
     homologous to our targets, so a centroid built from them is effectively a one-residue
     template from homologues. If a crude graft matches the latent method, RNAcoder adds
     nothing.
6. **Covariance is undefined at the proposed n** — a 32×32 matrix from n ≥ 20 has rank ≤ 19.
   Use shrinkage, a diagonal, or plain L2 in a PCA subspace, and report condition numbers.
7. **Leakage.** `configs/configs_data.py:160` fixes `train_pdb` at RNA entries released by
   **2025-06-30**; all analysed targets are post-cutoff; RNAcoder's PDB snapshot is later. The
   steering module may have seen structures the predictor was denied, so a positive result is
   partly "information Nucleo did not have" and must be stated that way. The encoder's
   `splits.txt` is **not** in the checkpoint directory — recover it or re-derive the
   non-redundant set. Exclude at 80%-identity-cluster and same-construct level, not per entry.
8. **Assert equal `n_mod_scored` across arms**; report stereo and no-stereo lDDT together.
9. `R_geom` is intra-residue only, so the optimiser can drive a reshaped base into a
   neighbour. Gradient descent on an encoder's input is an adversarial-example procedure, and
   restraints on bonds and angles do not constrain torsions — which is where latent distance
   is cheapest to buy. An inter-residue steric term belongs in the loss, not only in QC.

---

## 5. The documented fallback

If the gate fails after §3, the salvageable and genuinely non-circular piece is the
**PSU-vs-U discrimination test**: can the encoder tell Nucleo's predicted pseudouridine from
a uridine, and does the reference PSU embed where the predicted one does? Composition-identical
so no shortcut exists, needs only deposited structures and the existing `declared` runs, and
no GPU. PSU appears in 9SFQ, 9SDF and every 9H9*/9XT* target.

Expected effect sizes argue the same way: Ψ and the methyls differ from their parent by tenths
of an ångström locally (Sumita et al., *RNA* 2005, doi:10.1261/rna.2320605; Zhao et al.,
*Sci Adv* 2025, doi:10.1126/sciadv.adu0151), plausibly below per-residue lDDT noise at a 15 Å
inclusion radius. The cases where internal geometry is genuinely large — T6A, MIA — are one
site per target.

---

## 6. Skill shape, when and if it is earned

Model on `agentic/skills/motif-screen-and-steer/SKILL.md`: state the property as checkable
clauses, **screen** the existing pool first, and **steer** only what fails screening. For
modifications that is: encode each modified residue of each pooled structure, screen against
the code's reference distribution, and rectify only the failures — never the whole pool.
Report per-residue, and declare un-steerable codes in the funnel rather than silently skipping
them.

---

## 7. Immediate next actions

1. Fix 13FN's chain mapping in `shape_oracle.py` and re-run the gate with `PERARM=25` on
   `9s1d 11zj 9j5p 13fn 9sfq`.
2. Rebuild `place` as a neighbourhood superposition so a placement component is actually
   measured.
3. Decide from that whether the skill is worth building, and say so plainly either way. A
   negative is a legitimate, reportable outcome: *the deficit at modified nucleotides is
   positional, not chemical, so a local chemistry prior cannot fix it.*
