#!/usr/bin/env python3
"""The MSA arm of each target: the same inputs, with an a3m per protein AND per RNA chain.

The first series ran `--use_msa False` for every target and every arm. That is one
condition, recorded as one, and it is not the deployed one: five of the six analysed
targets are RNA inside a protein, and a protein folded from its sequence alone can
cost the complex a lot of accuracy (docs/inference.md section 3). This builds the
crossed condition -- same targets, same arms, same seeds, MSAs on -- so the two can
be compared without being pooled.

What changes and what does not
------------------------------
Only `proteinChain.unpairedMsaPath` is added. Sequences, stoichiometry, cofactors,
ions and the `modifications` blocks are copied byte-for-byte from `inputs/`, so a
difference between the two conditions is the MSA and nothing else.

RNA chains get their rMSA alignment the same way, keyed the same way: the queries are
named `r<NN>_<sha256(sequence)[:10]>` by build_rna_queries.py, searched by
rmsa_one.slurm and staged to `<name>.a3m` by scripts/msa/stage_msa.py. Pass --no-rna
to build the protein-only condition instead.

What the RNA alignments are and are not: they come from rMSA over Rfam + RNAcentral,
WITHOUT nt, which is 378 GB compressed and is not staged at this site. They are
therefore shallower than the alignments Nucleo was trained on, which used both. Seven
of this study's twelve RNA queries are 24 nt or shorter and will align to little or
nothing whatever the database; their depth is recorded per chain rather than assumed.

Which a3m belongs to which chain
--------------------------------
`inputs/proteins.fasta` names every distinct protein sequence of the study
`p<NN>_<sha256(sequence)[:10]>`, and the search job writes `<name>.a3m` under its
output directory. The mapping is therefore by sequence hash, never by chain letter
or by order: two targets that share a protein share its alignment, and a sequence
whose hash is absent from the fasta is an error rather than a silently MSA-free
chain.

The paths written are `__MSA_DIR__/<name>.a3m` for protein and
`__RNA_MSA_DIR__/<name>.a3m` for RNA: placeholders rather than real directories,
because JSON carries no variable expansion and a literal path here would pin these
inputs to one filesystem and one account. The two differ because the protein
alignments come from the ColabFold search and the RNA ones from rMSA, into separate
output directories. `predict_arm.slurm` substitutes both at launch, keeping the
committed inputs portable, and verifies before it spends a GPU that every path exists
and that each a3m's first record is that chain's own sequence -- for RNA as for
protein the loader checks only the LENGTH, so an alignment of a different molecule of
the same length would otherwise pass unnoticed.

    python experiments/modified_nt/scripts/build_rna_queries.py     # once, before this
    python experiments/modified_nt/scripts/build_msa_inputs.py \
        --targets 9s1d 11zj 9j5p 13fn 13fk 9sfq 9sdf 9sdq 21hp 21km
"""

import argparse
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent


def load_names(fasta: Path) -> dict[str, str]:
    """sha256(sequence)[:10] -> record name, from the study's protein fasta."""
    names, name, seq = {}, None, []

    def flush() -> None:
        if name and seq:
            s = "".join(seq)
            h = hashlib.sha256(s.encode()).hexdigest()[:10]
            if h != name.split("_")[-1]:
                sys.exit(f"{fasta}: record {name} does not match its own sequence hash {h}")
            names[h] = name

    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            flush()
            name, seq = line[1:].strip(), []
        elif line.strip():
            seq.append(line.strip())
    flush()
    return names


def load_rna_names(index: Path) -> dict[str, str]:
    """sha256(sequence)[:10] -> query name, from build_rna_queries.py's index.json."""
    names = {}
    for rec in json.loads(index.read_text()):
        h = hashlib.sha256(rec["sequence"].encode()).hexdigest()[:10]
        if h != rec["sha256_10"] or not rec["name"].endswith(h):
            sys.exit(f"{index}: record {rec['name']} does not match its own sequence hash {h}")
        names[h] = rec["name"]
    return names


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", default=str(HERE / "inputs"))
    ap.add_argument("--out", default=str(HERE / "inputs_msa"))
    ap.add_argument("--fasta", default=None, help="default <inputs>/proteins.fasta")
    ap.add_argument("--rna-index", default=None, help="default <inputs>/rna/index.json")
    ap.add_argument("--no-rna", action="store_true",
                    help="build the protein-only condition: leave RNA chains query-only")
    ap.add_argument("--rna-msa-dir", default="__RNA_MSA_DIR__",
                    help="what to write before <name>.a3m for RNA chains; see --msa-dir")
    ap.add_argument("--msa-dir", default="__MSA_DIR__",
                    help="what to write before <name>.a3m. The default is the placeholder "
                         "predict_arm.slurm substitutes at launch, which keeps these inputs free "
                         "of any one site's absolute paths; pass a real directory to pin them.")
    ap.add_argument("--targets", nargs="+", required=True)
    ap.add_argument("--arms", nargs="+", default=["declared", "parent"])
    args = ap.parse_args()

    inputs = Path(args.inputs)
    fasta = Path(args.fasta) if args.fasta else inputs / "proteins.fasta"
    names = load_names(fasta)
    msa_dir = args.msa_dir.rstrip("/")
    rna_msa_dir = args.rna_msa_dir.rstrip("/")
    out_root = Path(args.out)

    rna_names: dict[str, str] = {}
    if not args.no_rna:
        rna_index = Path(args.rna_index) if args.rna_index else inputs / "rna" / "index.json"
        if not rna_index.exists():
            sys.exit(f"no RNA query index: {rna_index}; run build_rna_queries.py first, "
                     f"or pass --no-rna to build the protein-only condition")
        rna_names = load_rna_names(rna_index)

    n_written = 0
    for target in args.targets:
        for arm in args.arms:
            src = inputs / target / f"{arm}.json"
            if not src.exists():
                sys.exit(f"no input to build from: {src}")
            entries = json.loads(src.read_text())
            n_prot = n_rna = 0
            for entry in entries:
                entry["name"] = f"{entry['name']}_msa"
                for e in entry["sequences"]:
                    chain = e.get("proteinChain")
                    if chain is not None:
                        h = hashlib.sha256(chain["sequence"].encode()).hexdigest()[:10]
                        if h not in names:
                            sys.exit(f"{target}/{arm}: a protein chain of {len(chain['sequence'])} "
                                     f"residues (sha {h}) is not in {fasta}; regenerate the fasta "
                                     f"and search it before building this arm")
                        chain["unpairedMsaPath"] = f"{msa_dir}/{names[h]}.a3m"
                        n_prot += 1
                        continue
                    chain = e.get("rnaSequence")
                    if chain is None or args.no_rna:
                        continue
                    h = hashlib.sha256(chain["sequence"].encode()).hexdigest()[:10]
                    if h not in rna_names:
                        sys.exit(f"{target}/{arm}: an RNA chain of {len(chain['sequence'])} "
                                 f"residues (sha {h}) is not in the query index; rerun "
                                 f"build_rna_queries.py and search it before building this arm")
                    chain["unpairedMsaPath"] = f"{rna_msa_dir}/{rna_names[h]}.a3m"
                    n_rna += 1
            dst = out_root / target / f"{arm}.json"
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_text(json.dumps(entries, indent=2) + "\n")
            print(f"{target:6} {arm:9} {n_prot} protein + {n_rna} RNA chain(s) given an a3m -> {dst}")
            n_written += 1
    print(f"\n{n_written} input(s) written under {out_root}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
