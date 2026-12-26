# Predicted structures

The 500 structures every number in `../RESULTS.md` is computed from: 10 targets x 2 arms
(`declared`, `parent`) x 5 seeds (101-105) x 5 samples, gzipped mmCIF, 103 MB.

```
structures/<target>/<arm>/<target>_<arm>_seed_<seed>_sample_<n>.cif.gz
```

**Raw model output.** No relax, no pLDDT restore, no 5'-phosphate repair: these are the files the
scorer read, not a deposition-quality bundle. The B-factor column carries pLDDT as the model wrote
it. `gunzip -c <file>` to read one.

**Conditions**, identical for every run and recorded per run in `MANIFEST.tsv`: `nucleo_post_casp`,
MSA off, templates off, custom CCD on, one H100. The MSA-free condition is a limitation of this
series, not a recommendation — see `../README.md`.

## Provenance

`MANIFEST.tsv` carries, per target and arm, the code revision that produced the run, the sha256 of
the input JSON the job actually read, and the sha256 of the input committed under `../inputs/`.
`input_matches_committed` is the honest reproducibility flag:

- **18 of 20 runs: `True`.** Re-running `scripts/predict_arm.slurm` from the committed input at that
  revision reproduces them.
- **9SDQ, both arms: `False`.** That run was launched from an earlier input carrying K and Mg ion
  entities that were dropped when the inputs were rebuilt, and it ran at a different revision
  (`db8d828`, against `e1a289a` for the other nine targets). Its structures are published here
  because its per-residue numbers are in `../RESULTS.md`, but the committed input does not
  reproduce them.

## Mapping to the scores

Every row of `../results/scores.tsv` names a structure here: the `model` column's basename plus
`.gz`, under `structures/<target>/<arm>/`. All 450 scored rows resolve. The 50 extra files are
9SDQ, which is measured per residue but was left out of the global sweep.

21HP and 21KM are included for completeness and are excluded from the analysis — see the
eligibility table in `../RESULTS.md`.
