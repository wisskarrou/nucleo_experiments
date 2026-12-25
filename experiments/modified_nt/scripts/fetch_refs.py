#!/usr/bin/env python3
"""Fetch reference structures as BIOLOGICAL ASSEMBLY 1, not the asymmetric unit.

Why this script exists
----------------------
`files.rcsb.org/download/<id>.cif.gz` serves the ASYMMETRIC UNIT. REFERENCE.md
SE-25 is explicit: "The reference must be the biological assembly, not the
asymmetric unit; benchmark/scoring uses what it is given." The first run of this
experiment used the ASU on both sides, which cost three targets:

  21HP  ASU = 5 copies of a 1:1 complex   assembly 1 = 1 protein + 1 RNA
  21KM  ASU = 3 copies                    assembly 1 = 1 + 1
  13FK  ASU = 2 copies                    assembly 1 = 1 + 1
  9SFQ  ASU = 1 copy of a DIMER's half    assembly 1 = 2 protein + 2 RNA
  9SDF  ASU = 1 copy                      assembly 1 = 2 + 2

so the inputs asked the model to rebuild a crystal packing arrangement for the
first three (mean tm 0.067 / 0.055 / 0.163) and to build half a homodimer for
the last two. The assembly file also carries `entity.subchains`, which is the
only honest source of per-entity copy number, and `entity.polymer_type`, which
removes the need to guess RNA vs DNA from the monomer names.

`-assembly1.cif.gz` is written to `<outdir>/<ID>.cif.gz`. A target with no
assembly file falls back to the ASU and is recorded as `source=asu` in
`fetch_report.tsv`, so no analysis can silently mix the two.
"""

import argparse
import csv
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import gemmi

HERE = Path(__file__).resolve().parent.parent

ASSEMBLY_URL = "https://files.rcsb.org/download/{pid}-assembly{n}.cif.gz"
ASU_URL = "https://files.rcsb.org/download/{pid}.cif.gz"
UA = "structure-benchmark-client/1.0"


def fetch(url: str) -> bytes | None:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        return urllib.request.urlopen(req, timeout=180).read()
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        raise


def describe(path: Path) -> dict:
    """Per-entity copy counts and composition, from the file actually written."""
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    rna = prot = dna = 0
    het = []
    for e in st.entities:
        n = len(e.subchains)
        if e.entity_type == gemmi.EntityType.Water:
            continue
        if e.entity_type == gemmi.EntityType.Polymer:
            if e.polymer_type == gemmi.PolymerType.Rna:
                rna += n
            elif e.polymer_type == gemmi.PolymerType.Dna:
                dna += n
            elif e.polymer_type in (gemmi.PolymerType.PeptideL,
                                    gemmi.PolymerType.PeptideD):
                prot += n
        else:
            names = {r.name for ch in st[0] for r in ch if r.subchain in set(e.subchains)}
            het.extend(sorted(names))
    return {
        "n_rna_copies": rna, "n_dna_copies": dna, "n_protein_copies": prot,
        "n_model_chains": len(st[0]),
        "n_residues": sum(1 for ch in st[0] for r in ch),
        "het": ";".join(sorted(set(het))),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", nargs="+", required=True)
    ap.add_argument("--outdir", default=str(HERE / "stage1_gates" / "refs_assembly1"))
    ap.add_argument("--assembly", type=int, default=1)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    rows = []

    for pid in args.targets:
        pid = pid.upper()
        dst = out / f"{pid}.cif.gz"
        src = "cached"
        if args.force or not (dst.exists() and dst.stat().st_size > 0):
            data = fetch(ASSEMBLY_URL.format(pid=pid, n=args.assembly))
            src = f"assembly{args.assembly}"
            if data is None:
                data = fetch(ASU_URL.format(pid=pid))
                src = "asu"
                if data is None:
                    rows.append({"pdb_id": pid, "source": "MISSING"})
                    print(f"{pid}: NOT FOUND", file=sys.stderr)
                    continue
            dst.write_bytes(data)
            time.sleep(0.15)
        row = {"pdb_id": pid, "source": src, "path": str(dst)}
        row.update(describe(dst))
        rows.append(row)
        print(f"{pid}: {src}  rna={row['n_rna_copies']} dna={row['n_dna_copies']} "
              f"prot={row['n_protein_copies']} res={row['n_residues']} het={row['het'][:60]}")

    fields = ["pdb_id", "source", "n_rna_copies", "n_dna_copies", "n_protein_copies",
              "n_model_chains", "n_residues", "het", "path"]
    rep = out / "fetch_report.tsv"
    with rep.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    print(f"\nwritten: {rep}")
    if any(r["source"] == "asu" for r in rows):
        print("WARNING: some targets fell back to the ASU; they are not comparable "
              "with the assembly targets and are flagged source=asu", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
