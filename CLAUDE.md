@AGENTS.md

`AGENTS.md` (imported above) is the upstream repo index, rules and skills for every coding agent, Claude Code
included. Claude Code finds the skills through `.claude/skills`, a link to `agentic/skills/`.

Everything below is specific to **this fork** (`nucleo_experiments`): a working copy of Nucleo used to run
experiments, chiefly on **modified nucleotides**. It overrides `AGENTS.md` wherever the two differ (this machine
is macOS, not Linux; the cluster is Slurm, not LSF).

## The machines

| Where | What it is | What runs there |
|---|---|---|
| this laptop (macOS, Apple silicon, no CUDA) | where code is written | editing, unit tests, input-JSON building, scoring, analysis, plots |
| Jean Zay (`ssh jz2`, Linux, NVIDIA GPUs, Slurm) | the compute | every prediction, training and relax run |

Nothing that needs a GPU runs here, and no code is written there — the Jean Zay checkout is a mirror of this
one, overwritten on every push.

## Pipeline

1. **Write and test here.** Env `nucleo_mac` (`environment-macos.yml`, built with conda; see *Local environment*
   below). Run the CPU tests before anything goes to the cluster.
2. **Push, then launch there.** `bash scripts/jz/push.sh` mirrors the checkout to `$SCRATCH/nucleo_experiments` on
   Jean Zay, then `ssh jz2` and `sbatch` the job from that directory. Outputs go to
   `$SCRATCH/nucleo_runs/<run_name>`; `bash scripts/jz/pull.sh <run_name>` brings them back into `runs/`
   (git-ignored) for analysis here.
3. **Commit only what is validated.** A change is committed and pushed to GitHub once it has run and its result
   was checked — not before. Commit only when asked (`AGENTS.md` rule), and never commit weights, run outputs
   or `.env`.

## Local environment

```bash
conda env create -f environment-macos.yml   # env nucleo_mac, CPU/MPS, arm64
conda activate nucleo_mac
pip install -e .
export PYTHONPATH=$PWD
python -m pytest tests -m "not gpu and not data and not slow" -q
```

The env drops the CUDA-only packages (`triton`, `deepspeed`, the four `cuequivariance*`, `nvidia-ml-py`) and
installs CPU PyTorch; every other pin matches `environment.yml`. The model imports and runs on CPU through its
PyTorch fallbacks (`[layers] no GPU of compute capability 8.x or 9.x: using torch layer norm`) — enough to check
shapes and wiring, far too slow for a real prediction. The env also carries GNU `coreutils` and `bash` 5,
because the repo's shell scripts assume `sha256sum` and `mapfile`, which macOS does not ship.

Status: 336 of the CPU tests pass; `tests/test_agentic_public_set.py` (2 tests) fails on macOS only because it
builds a PATH of `/usr/bin:/bin`, where GNU `sha256sum` is absent. Not a code defect — do not "fix" the test.

Weights are not in git: `bash scripts/fetch_weights.sh` on each machine (needed on Jean Zay; on the laptop only
if a checkpoint is being inspected).

## Jean Zay

- `scripts/jz/push.sh` — rsync mirror, `--delete`, excluding `.git`, `.env`, caches, `*.pt` under
  `release_data/checkpoints/`, `release_data/ccd_cache/`, `output/`, `runs/`. Weights and outputs on Jean Zay
  therefore survive a push; stale code does not. It writes the pushed commit to `.pushed_rev` in the mirror, and
  jobs record that string with their outputs, so every result names the code that produced it.
- `scripts/jz/pull.sh <run_name>` — rsync outputs back to `runs/<run_name>`. Never deletes.
- `scripts/jz/predict.slurm` — job template, one GPU, one `predict_rna.py` run. **Not yet validated on Jean
  Zay**: the account, partition and module names are placeholders to check against `idrproj` and `module avail`.
- `docs/lsf.md` and `agentic/` launchers are LSF; translate their submit lines to `sbatch`, do not run them.
- Compute on the scheduler, never on a login node (`AGENTS.md`) — env builds, tests, scoring and relax included.

## What goes in the code, and what does not

- **Commit messages are one line.** No body.
- **Nothing in a commit message or a code comment refers to this internal setup**: the reviewer
  subagents below, their findings by id ("review finding F6"), or the skills machinery. The
  code is read by users of Nucleo; how the work gets made is not part of what is delivered.
  A reviewer's finding becomes the technical reason in the code's own terms — write "a
  stereocheck removes a residue with out-of-tolerance bonds instead of penalising it, so a
  failed graft vanishes from the mean", never "review finding F6". Reasoning longer than one
  line belongs in a comment or a doc, not a commit body.

## Reviewer subagents

Three reviewers in `.claude/agents/`, **local to this machine and not tracked in git**. Use them by name with
the Agent tool; each reports, none edits.

| Agent | Call it | Asks |
|---|---|---|
| `scientific-reviewer` | before running an experiment | is the design sound, controlled and able to answer the question? |
| `code-reviewer` | before a GPU run, and before any commit | is the implementation correct, non-duplicative, honest about failure? |
| `integrity-reviewer` | before writing down a conclusion | do these numbers support this claim, at this scope? |

`code-reviewer` is deliberately independent and adversarial: it assumes the code is wrong until shown otherwise,
and reports findings with a concrete failure path rather than agreeing. Pass it the diff or the files, and do
not defend the code to it — fix what it finds or state why the finding does not apply.

Give each reviewer the artefact and its context explicitly (the proposal text, the files or diff, the run
outputs with their paths); a subagent starts without this conversation.

## Experiment conventions for this fork

- Each experiment lives in its own directory with its inputs, the exact command, the pushed revision, and its
  outputs or a pointer to the `runs/` folder. A result whose code revision is unknown is not a result.
- Modified nucleotides: check CCD coverage of each modified residue before predicting, and record how a residue
  the CCD does not cover was handled. Report per-residue, not only per-target, metrics — global TM-score is
  mostly blind to a local chemical change.
- Every metric in a claim comes from `benchmark/scoring` (`AGENTS.md`); a proxy is labelled as one.
- The published numbers in `evals/paper_results/` are a reference to verify against, never to overwrite.
