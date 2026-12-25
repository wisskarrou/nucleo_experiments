# Proposal: rectifying Nucleo's modified nucleotides with RNAcoder's latent space

Status: **for scientific review**, not yet run. Code revision at writing: `v1.0.4-9-g4e4b373`.

## 1. The question

Nucleo predicts modified nucleotides measurably worse than canonical ones. Does using
RNAcoder's modification-aware latent space to rectify the predicted atomic coordinates of
each modified residue improve local accuracy at those residues?

Three arms, one per-residue endpoint:

| arm | what it is |
|---|---|
| `parent` | modifications removed from the input; model sees plain A/C/G/U |
| `declared` | true modification codes at deposited positions (already run) |
| `declared + RNAcoder` | `declared`, with each modified residue's coordinates rectified post hoc |

## 2. What we already measured (motivation, and the ceiling)

Per-residue lDDT, 5 structures per arm, scored against the deposited assembly reference:

| target | modified sites | declared: mod / canon / Δ | parent Δ |
|---|---|---|---|
| 9S1D | 3 | 0.9099 / 0.9412 / −0.031 | −0.052 |
| 11ZJ | 2 | 0.5554 / 0.6314 / −0.076 | −0.133 |
| 13FN | 1 (T6A) | 0.1204 / 0.6912 / −0.571 | −0.621 |
| 9SFQ | 16 | 0.6007 / 0.6348 / −0.034 | — |

Modified residues score worse than canonical in every target and both arms. Two confounds
are open and are being handled separately: position (modifications sit in flexible loops)
and, for declared-vs-parent only, the missing-atom artefact (now addressed by shared-atom
references).

## 3. Why RNAcoder can speak to this

`checkpoints/residues/gs_v2_res_eq_5A_lat32/` — verified from the checkpoint itself:

```
encoder_type  equiformerv3     latent_dim 32     n_residues 1     predict_residue_types True
```

- **All-atom, local, context-free.** One token per residue, from its heavy atoms alone.
- **Modification-aware.** Trained to rebuild every heavy atom, atom type and residue type,
  modified nucleotides included; the decoder carries a 19-way `modified_residue_head`.
- **Encodes any modification.** With `nt_types="all"`, residues with no RNATOM37 entry get a
  graph-only representation usable for inference with the equivariant encoder. So T6A, MIA,
  UR3, 4OC, SRA, A1L3P, A1I9V, 4AC and I2T are encodable even though they are outside the
  19-code head.
- **Invariant pooled output**, by the repo's own statement and by construction (equiformer).

Our 19 distinct codes: 10 inside the 19-way head (`1MA 2MG 4SU 5MC G7M MA6 OMC OMG OMU PSU`),
9 outside (`4AC 4OC A1I9V A1L3P I2T MIA SRA T6A UR3`). The head alone would exclude 13FN's
T6A and 9J5P's MIA — precisely the two catastrophic cases — which is why the target in latent
space is an **empirical centroid**, not the classifier.

## 4. Method

### 4.1 Reference centroids, per modification code

For each code, harvest deposited examples of that residue from the PDB (chains containing it),
encode each with the RNAcoder residue encoder, and keep:

- `c_code` — the centroid of those tokens,
- `S_code` — their covariance / spread, so "far from the centroid" is in units of the family's
  own natural variation rather than raw L2,
- `n_code` — how many examples, recorded with every downstream number.

A code with too few examples (threshold to set, provisionally 20) is **not steered**; it is
reported as unsupported rather than steered from a centroid estimated off three points.

Validation of the centroid construction: for the 10 catalogued codes, check that
centroid-nearest-code agrees with the 19-way `modified_residue_head` argmax. Agreement
validates the centroid as a stand-in for the head; disagreement means the centroid is not
measuring what the head measures, and the method stops there.

### 4.2 Detection

For each modified residue in Nucleo's `declared` output: encode its predicted heavy atoms,
obtain `z0`, and compute the Mahalanobis distance to its declared code's centroid. This alone
is a result worth reporting — **does Nucleo build modified nucleotides that RNAcoder
recognises as that modification?** — independent of any steering.

### 4.3 Rectification

The decoder cannot serve the 9 uncatalogued codes (no atom37 slot layout). Instead, optimise
the coordinates directly, exploiting the encoder's differentiability:

```
minimise over X:  ‖E(X) − c_code‖²_{S_code}  +  λ_geom·R_geom(X)  +  λ_anchor·‖X − X0‖²
```

- `X` — the residue's heavy-atom coordinates from Nucleo, `X0` their initial value.
- `R_geom` — bond lengths and angles against the residue's CCD ideal, so the optimiser cannot
  buy latent proximity with broken chemistry.
- `λ_anchor` — keeps the result near Nucleo's prediction; the arm is a *rectification*, not a
  replacement.

**What this can and cannot do.** The loss is invariant to rigid motion of `X`, so the gradient
cannot translate or rotate the residue: it reshapes internal geometry only, leaving placement
in the fold untouched. If Nucleo's deficit at modified sites is mostly *placement*, this method
cannot help, by construction. That makes §4.4 a precondition, not a nicety.

### 4.4 Precondition: is the deficit internal or positional?

Before any steering, decompose the per-residue lDDT deficit at modified sites into

- **internal** — RMSD of the residue's own atoms after superimposing that residue alone;
- **positional** — RMSD of the residue's frame relative to its neighbours.

If positional dominates everywhere, the proposal is answered in the negative without spending
anything further, and that is a legitimate outcome to report.

### 4.5 Controls

- **Wrong-centroid control.** Steer toward a *different* modification's centroid. Must degrade
  per-residue lDDT. If it improves it, the pipeline is fitting something other than chemistry
  and nothing else in the arm is interpretable.
- **Already-correct control.** For residues the detector says are already at their centroid,
  steering must be approximately a no-op.
- **Canonical control.** Run the same rectification on canonical residues toward their own
  centroid. Any systematic improvement there is a generic smoothing effect, not a modification
  result, and must be subtracted.

### 4.6 QC

Rectified coordinates are edited structures and get the same gates as a relaxed prediction:
OST and Phenix clash checks via `scripts/relax_qc/bundle_qc.py`, plus bond-geometry checks.
A structure that fails QC is reported as failed, not quietly scored.

## 5. Endpoint and statistics

Primary: per-residue `lddt_ost` at modified sites, via `benchmark/scoring`, against the
shared-atom references, paired within target across the three arms. Per-arm means over 25
structures (5 seeds × 5 samples). Reported per target; pooled only with 9SFQ/9SDF and the
9H9* family clustered, since they are not independent molecules.

Secondary: per-atom pLDDT at modified sites (calibration), and the detector's Mahalanobis
distance before and after.

## 6. Honest limits

1. The encoder is invariant to rigid motion, so placement errors are out of reach (§4.3).
2. 9 of 19 codes need empirical centroids; their quality depends on PDB example counts.
3. RNAcoder was trained on deposited structures, which include some of our targets. Centroids
   built from examples of the same deposition would leak. Centroids must exclude the target
   being rectified; this must be enforced in code, not by intention.
4. Post-hoc coordinate editing is not how Nucleo would deploy this. A fairer, more expensive
   variant feeds the rectified geometry back as an atom template and re-predicts. Out of scope
   here, worth naming.
5. The arm is tested on `declared` runs that already exist, so no new prediction is needed —
   but that also means the comparison is to one checkpoint's output, not to Nucleo in general.
