#!/usr/bin/env python3
"""Tabulate the alignment depth actually obtained for every chain of the MSA series.

The depth is the condition, not a detail: seven of the twelve RNA queries are 24 nt
or shorter and no database can align them meaningfully, and the RNA alignments come
from RNAcentral WITHOUT nt, so they are shallower than the ones Nucleo trained on.
This reads the staged a3m files and reports what each chain really got, so a claim
about the MSA series can be checked against it.

    python experiments/modified_nt/scripts/msa_depth_report.py \
        --rna-msa-dir runs/modnt_rna_msa/a3m \
        --protein-msa-dir runs/modnt_protein_msa

Depth counts sequences INCLUDING the query, so depth 1 means "query only": the
search found nothing, and that chain is effectively MSA-free whatever the run is
labelled.
"""
import argparse
import hashlib
import json
import pathlib
import sys


def depth(path):
    """Sequences in an a3m, query included. None if the file is absent."""
    if not path.is_file():
        return None
    n = 0
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", default="experiments/modified_nt/inputs")
    ap.add_argument("--rna-index", default="experiments/modified_nt/inputs/rna/index.json")
    ap.add_argument("--rna-msa-dir", required=True)
    ap.add_argument("--protein-msa-dir", required=True)
    a = ap.parse_args()

    rna_dir = pathlib.Path(a.rna_msa_dir)
    pro_dir = pathlib.Path(a.protein_msa_dir)
    # index is a LIST of records: {name, sha256_10, length, targets, sequence}.
    index = json.loads(pathlib.Path(a.rna_index).read_text())
    by_seq = {e["sequence"]: e["name"] for e in index}

    pro_names = {}
    fasta = pathlib.Path(a.inputs) / "proteins.fasta"
    if fasta.is_file():
        name = None
        for line in fasta.read_text().splitlines():
            if line.startswith(">"):
                name = line[1:].split()[0]
            elif name and line.strip():
                pro_names.setdefault("".join(line.split()), name)

    rows = []
    for target_dir in sorted(pathlib.Path(a.inputs).iterdir()):
        if not target_dir.is_dir() or target_dir.name == "rna":
            continue
        decl = target_dir / "declared.json"
        if not decl.is_file():
            continue
        doc = json.loads(decl.read_text())
        for item in doc if isinstance(doc, list) else [doc]:
            for chain in item.get("sequences", []):
                if "rnaSequence" in chain:
                    seq = chain["rnaSequence"]["sequence"]
                    name = by_seq.get(seq)
                    d = depth(rna_dir / f"{name}.a3m") if name else None
                    kind = "rna"
                elif "proteinChain" in chain:
                    seq = chain["proteinChain"]["sequence"]
                    name = pro_names.get(seq)
                    d = depth(pro_dir / f"{name}.a3m") if name else None
                    kind = "protein"
                else:
                    continue
                rows.append((target_dir.name, kind, name or "?", len(seq), d))

    print(f"{'target':8} {'kind':8} {'query':16} {'len':>5} {'depth':>8}")
    missing = 0
    queryonly = 0
    for t, k, n, L, d in rows:
        shown = "MISSING" if d is None else str(d)
        if d is None:
            missing += 1
        elif d <= 1:
            queryonly += 1
        print(f"{t:8} {k:8} {n:16} {L:5d} {shown:>8}")
    print()
    print(f"{len(rows)} chains, {missing} with no alignment file, "
          f"{queryonly} query-only (depth <= 1)")
    if missing:
        print("MISSING means the search never produced that a3m: do not report those "
              "runs as MSA runs for that chain.", file=sys.stderr)
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
