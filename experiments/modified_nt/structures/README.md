# Predicted structures

The 1,000 structures every number in `../RESULTS.md` is computed from, gzipped mmCIF, 205 MB:
10 targets × 2 arms (`declared`, `parent`) × **2 MSA conditions** × 5 seeds (101–105) × 5 samples.

```
structures/<target>/<arm>/<target>_<arm>_seed_<seed>_sample_<n>.cif.gz            # MSA-free
structures/<target>/<arm>_msa/<target>_<arm>_msa_seed_<seed>_sample_<n>.cif.gz    # primary
```

The condition is in the directory name, in the file name, and inside the file itself
(`_entry.id 9sfq_declared_msa`, `data_9sfq_declared_msa_…_predicted_by_nucleo`), so a file
separated from its folder still identifies which condition produced it.

Targets: `9s1d 9j5p 13fn 13fk 11zj 9sfq 9sdf 9sdq 21hp 21km`.

```bash
gunzip -c structures/9sfq/declared_msa/9sfq_declared_msa_seed_101_sample_0.cif | head -40
```

**Raw model output.** No relax, no pLDDT restore, no 5′-phosphate repair: these are the files the
scorer read, not a deposition-quality bundle. The B-factor column carries pLDDT as the model wrote
it.

## The two conditions

| | `<arm>_msa/` — **primary** | `<arm>/` — secondary |
|---|---|---|
| MSA | protein MSA + RNA rMSA on every chain | off |
| code revision | `d36196e+dirty` | `e1a289a` (9SDQ: `db8d828`) |
| checkpoint | `nucleo_post_casp` | same |
| templates / relax / CCD | off / none / custom CCD on | same |

`git diff e1a289a d36196e -- nucleo/ configs/ runner/ benchmark/` is empty, so the two conditions
ran the same model and the same scoring code. They are reported side by side in `../RESULTS.md`
and must not be pooled. The RNA alignments are rMSA over RNAcentral + Rfam with NCBI `nt` omitted,
so they are shallower than the checkpoint's training alignments; per-chain depth is in
`../RESULTS.md`.

## Provenance

`MANIFEST.tsv` carries one row per target × arm × condition (40 rows): the code revision, the
sha256 of the input JSON the job actually read, and the sha256 of the committed input.
`input_matches_committed` is the honest reproducibility flag.

- **All 20 primary-condition runs: `True`.** The committed input is
  `../inputs_msa/<target>/<arm>.json`, which carries `__MSA_DIR__` and `__RNA_MSA_DIR__`
  placeholders so it stays machine-independent. `input_sha256_committed` is the sha256 **after**
  the substitution `scripts/predict_arm.slurm` performs, and it reproduces each job's recorded
  hash exactly.
- **18 of 20 MSA-free runs: `True`**, from `../inputs/<target>/<arm>.json`.
- **9SDQ MSA-free, both arms: `False`.** That run was launched from an earlier input carrying K and
  Mg ion entities that were dropped when the inputs were rebuilt, and at a different revision
  (`db8d828`). Its structures are published because its per-residue numbers are in `../RESULTS.md`,
  but the committed input does not reproduce them. Its **primary-condition** arms do not have this
  problem.

## Mapping to the scores

`../results/scores_cmp_<target>.tsv` has 100 rows per target — 2 conditions × 2 arms × 25
structures — and its `condition` column (`msa` / `nomsa`) picks the directory:

| `condition` | directory |
|---|---|
| `nomsa` | `structures/<target>/<arm>/` |
| `msa` | `structures/<target>/<arm>_msa/` |

The `model` column's basename plus `.gz` is the file name.

21HP and 21KM are included for completeness and are excluded from the analysis — 21KM's reference
has four modelled residues and 21HP's fold fails. See the eligibility table in `../RESULTS.md`.
