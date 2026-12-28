#!/usr/bin/env python3
"""The RNA query fastas of the study, one per distinct chain sequence, for rMSA.

The protein side names each distinct sequence `p<NN>_<sha256(sequence)[:10]>` in
`inputs/proteins.fasta`; this names RNA queries by hash ALONE, writing one
single-sequence fasta per query because rMSA.pl takes exactly one sequence at a time:

    inputs/rna/rna_<sha256(sequence)[:10]>.fasta

No ordinal, on purpose, and unlike the protein side. An ordinal is a property of the
set, not of the sequence: adding or dropping one target renumbers the rest, and an
alignment already computed on the cluster as `r03_<hash>.afa` would become
unreachable under the regenerated index even though its sequence had not changed --
costing a re-run of rMSA to buy nothing. The hash already identifies the sequence.

The hash is of the chain sequence as it appears in the input JSON, so the alignment
can be matched back to a chain by sequence and never by chain letter or by order.
Two targets that share an RNA share its alignment.

Declared and parent arms carry the SAME rnaSequence string -- a modification is a
separate `modifications` entry, not a different letter -- so one alignment serves
both arms of a target. That is what makes the MSA a shared, arm-independent input
rather than something that could itself differ between the arms being compared.

The body is written as rMSA expects and as scripts/msa/rmsa_one.sh writes it:
upper case, T -> U, anything outside ACGU -> N. Every sequence in this study is
already pure ACGU, so that normalisation is currently a no-op guard.

    python experiments/modified_nt/scripts/build_rna_queries.py
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent


def normalise(seq: str) -> str:
    """Upper case, T -> U, non-ACGU -> N, as rMSA's own query preparation does."""
    return re.sub(r"[^ACGU]", "N", seq.strip().upper().replace("T", "U"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", type=Path, default=HERE / "inputs",
                    help="directory of <target>/<arm>.json input files. Defaults to the "
                         "ORIGINAL inputs, not inputs_msa/: inputs_msa/ is built by "
                         "build_msa_inputs.py, which needs this script's index.json first, "
                         "so defaulting to it would be a cycle.")
    ap.add_argument("--out", type=Path, default=HERE / "inputs" / "rna",
                    help="directory to write the query fastas into")
    args = ap.parse_args()

    found: dict[str, dict] = {}
    for path in sorted(args.inputs.glob("*/*.json")):
        target = path.parent.name
        if target == "rna":
            continue  # this script's own output directory lives under inputs/
        for entry in json.load(path.open()):
            for item in entry["sequences"]:
                chain = item.get("rnaSequence")
                if not chain:
                    continue
                seq = chain["sequence"]
                h = hashlib.sha256(seq.encode()).hexdigest()[:10]
                rec = found.setdefault(h, {"seq": seq, "targets": set()})
                if rec["seq"] != seq:
                    raise SystemExit(f"sha256 prefix collision on {h}: two sequences")
                rec["targets"].add(target)

    if not found:
        raise SystemExit(f"no RNA chains found under {args.inputs}")

    args.out.mkdir(parents=True, exist_ok=True)
    # Longest first: only the order of the report and of index.json, never the names.
    order = sorted(found.items(), key=lambda kv: (-len(kv[1]["seq"]), kv[0]))
    index = []
    for h, rec in order:
        name = f"rna_{h}"
        body = normalise(rec["seq"])
        (args.out / f"{name}.fasta").write_text(f">{name}\n{body}\n")
        index.append({"name": name, "sha256_10": h, "length": len(body),
                      "targets": sorted(rec["targets"]), "sequence": rec["seq"]})
        print(f"{name}  {len(body):>4} nt  {','.join(sorted(rec['targets']))}")

    (args.out / "index.json").write_text(json.dumps(index, indent=2) + "\n")
    print(f"\n{len(index)} query fastas and index.json under {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
