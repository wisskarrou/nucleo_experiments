#!/usr/bin/env python3
"""Build the per-target input JSONs for the arms of the modified-nucleotide study.

Arms
  declared  : the true modification CCD codes at their deposited positions
  parent    : identical, modifications removed (each position left as its parent base)

Everything below is read from BIOLOGICAL ASSEMBLY 1 (scripts/fetch_refs.py), never
the asymmetric unit: REFERENCE.md SE-25 requires it of the reference, and the input
has to match the reference it will be scored against.

Stoichiometry
  `count` per entity is `len(entity.subchains)` in assembly 1. The first run used
  the ASU instead and so asked the model to rebuild a crystal packing (21HP: 5
  copies of a 1:1 complex, mean tm 0.067) or half a homodimer (9SFQ: 1 of 2).

Entity type
  `entity.polymer_type` (Rna / Dna / PeptideL), not a vote over monomer names.
  The name vote called DNA "RNA", because `prep.one_letter` maps DA/DC/DG/DU to
  canonical RNA letters through gemmi's table; a DNA chain was then emitted as
  `rnaSequence` while `prep._is_rna_residue` deleted it from the reference.

Cofactors
  Non-polymer entities of assembly 1 are kept in EVERY arm, except water and the
  crystallisation aids in CRYST_AIDS. A single-atom ion is kept only when it
  coordinates the RNA or a kept cofactor (<= COORD_CUTOFF). These are the species
  that hold a flipped-out modified base in an active site -- AKG + Mn for the
  ALKBH5 targets, SAO and SFG for the methyltransferases -- so omitting them while
  asking whether the modified residue is placed correctly removes the main
  determinant of the answer. benchmark/scoring strips them before scoring (SE-23),
  so they change the prediction, never the metric.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import gemmi

HERE = Path(__file__).resolve().parent.parent
REPO = HERE.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))

CANON = {"A", "C", "G", "U"}
COORD_CUTOFF = 3.0   # A, ion kept only if it coordinates RNA or a kept cofactor

# Crystallisation aids, cryoprotectants and buffer components. Dropped from every
# arm, per the evaluation convention in AGENTS.md. This is a blocklist of things
# that are definitely not functional, not an allow-list of things that are.
CRYST_AIDS = {
    "GOL", "PEG", "PGE", "1PE", "2PE", "P6G", "PG4", "PGO", "EDO", "MPD", "MRD",
    "SO4", "PO4", "ACT", "ACY", "FMT", "DMS", "TRS", "EPE", "MES", "CIT", "FLC",
    "IPA", "BME", "DTT", "TCE", "AZI", "CAC", "BTB", "BIS", "NHE", "SIN_BUFFER",
    "GLY", "IMD", "NH4", "CL", "BR", "IOD", "SCN", "NO3", "UNX", "UNL",
}


def heavy_atom_counts(ccd_dir: Path) -> dict:
    """Heavy-atom count per CCD code, from the official definitions.

    The token cost of a declared modification is one token PER HEAVY ATOM
    (nucleo/data/core/parser.py:add_centre_atom_mask), so a hydrogen-inclusive
    count overstates the budget. code_gates.tsv's n_atoms does include hydrogens
    (2MG 41 vs 25 heavy), which is why the funnel's token step used a flat 22.
    """
    out = {}
    for f in sorted(ccd_dir.glob("*.cif")):
        try:
            block = gemmi.cif.read_string(f.read_text()).sole_block()
        except Exception as e:                      # noqa: BLE001 - reported, not hidden
            print(f"  WARNING: unreadable CCD definition {f.name}: {e}", file=sys.stderr)
            continue
        syms = block.find_values("_chem_comp_atom.type_symbol")
        n = sum(1 for s in syms if gemmi.cif.as_string(s).strip().upper() not in ("H", "D"))
        if n:
            out[f.stem.upper()] = n
    return out


def ring_atom_letter(atoms: set) -> str:
    """prep.letter_from_atoms' rule (benchmark/scoring/prep.py:85-103)."""
    if {"N9", "C8"} & atoms:
        return "A" if "N6" in atoms else ("G" if "O6" in atoms else "N")
    if {"N1", "C2"} <= atoms:
        return "C" if "N4" in atoms else ("U" if "O4" in atoms else "N")
    return "N"


def rna_letter(name: str, ccd_one: dict, ccd_atoms: dict) -> str:
    """Parent base for a monomer name; '' when unresolvable.

    Three steps. Step 1 and step 3 are the two the SCORER uses on the reference
    side (`prep.Chain.seq` = `prep.one_letter` then `prep.letter_from_atoms`), so
    they make input and reference agree. Step 2, the CCD's own one_letter_code,
    has no counterpart in the scorer: it is kept because wwPDB leaves '?' on
    several real modifications, but a code whose CCD letter disagrees with its
    ring atoms would get different parents on the two sides. None of the codes in
    this study does; `--strict-parent` makes that a hard error rather than a hope.
    """
    from scoring.prep import one_letter
    c = one_letter(name)
    if c in CANON:
        return c
    atoms = set(ccd_atoms.get(name.strip().upper(), ()))
    c2 = (ccd_one.get(name) or "").upper()
    c3 = ring_atom_letter(atoms) if atoms else ""
    if c2 in CANON:
        return c2
    return c3 if c3 in CANON else ""


def cofactors(st: gemmi.Structure, rna_subchains: set, max_ions: int = 8) -> tuple:
    """(kept, dropped) non-polymer species of the assembly, as (name, count)."""
    model = st[0]
    sub_res = {}
    for ch in model:
        for r in ch:
            sub_res.setdefault(r.subchain, []).append(r)

    kept_multi, ions, dropped = {}, {}, {}
    for e in st.entities:
        if e.entity_type in (gemmi.EntityType.Water, gemmi.EntityType.Polymer):
            continue
        for sub in e.subchains:
            for r in sub_res.get(sub, []):
                nm = r.name.strip().upper()
                n_heavy = sum(1 for a in r if a.element != gemmi.Element("H"))
                if nm in CRYST_AIDS:
                    dropped[nm] = dropped.get(nm, 0) + 1
                elif n_heavy <= 1:
                    ions.setdefault(nm, []).append(r)
                else:
                    kept_multi[nm] = kept_multi.get(nm, 0) + 1

    # An ion is kept only when it coordinates a MODIFIED residue or a kept
    # cofactor -- not merely "the RNA". The argument for including metals is that
    # they hold a flipped-out modified base in an active site; it is not an
    # argument for every structural metal in a ribosome. Anchoring on the whole
    # RNA kept 56 Mg and 27 K at 9H8G, which adds 83 tokens, departs from
    # AGENTS.md's convention of dropping single-atom ions, and answers a question
    # nobody asked. Anchoring on the modified residues keeps the few that bear on
    # the measurement.
    anchors = []
    for ch in model:
        for r in ch:
            is_mod_rna = (r.subchain in rna_subchains
                          and r.name.strip().upper() not in CANON)
            if is_mod_rna or r.name.strip().upper() in kept_multi:
                anchors.extend(a.pos for a in r)

    scored = []
    for nm, residues in ions.items():
        for r in residues:
            d = min((a.pos.dist(p) for a in r for p in anchors), default=1e9)
            scored.append((d, nm))
    scored.sort()
    kept_ions = {}
    n_kept = 0
    for d, nm in scored:
        if d <= COORD_CUTOFF and n_kept < max_ions:
            kept_ions[nm] = kept_ions.get(nm, 0) + 1
            n_kept += 1
        else:
            dropped[nm] = dropped.get(nm, 0) + 1

    return ({**kept_multi}, kept_ions, dropped)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", nargs="+", required=True, help="PDB ids")
    ap.add_argument("--refdir", default=str(HERE / "stage1_gates" / "refs_assembly1"),
                    help="biological-assembly references from scripts/fetch_refs.py")
    ap.add_argument("--ccd-defs", default=str(HERE / "stage1_gates" / "ccd_defs"))
    ap.add_argument("--outdir", default=str(HERE / "inputs"))
    ap.add_argument("--available-codes",
                    default=str(HERE / "stage1_gates" / "ccd_in_run_cache.txt"),
                    help="codes present in the CCD cache the RUN will load, one per "
                         "line, from scripts/check_run_ccd.py on the compute host. A "
                         "code absent from it is substituted by its parent base in "
                         "EVERY arm and recorded, because get_component_atom_array "
                         "returns None for it and json_parser then raises.")
    ap.add_argument("--max-tokens", type=int, default=0)
    ap.add_argument("--band-margin-abs", type=int, default=64,
                    help="reject a target with any arm within this many tokens of a "
                         "precision boundary (2560 / 3840)")
    ap.add_argument("--band-margin-frac", type=float, default=0.03,
                    help="same, as a fraction of the target's token count")
    ap.add_argument("--drop-unbuildable-het", action="store_true",
                    help="if a cofactor or ion is absent from the run's CCD cache, "
                         "drop it and record it rather than failing the target. Off "
                         "by default: dropping a cofactor changes the condition, and "
                         "doing so silently is how the first cofactor run broke.")
    ap.add_argument("--max-ions", type=int, default=8,
                    help="cap on single-atom ions kept per target. The scientific "
                         "case is for the metal that holds a flipped-out modified "
                         "base in an active site, not for every structural metal in "
                         "an rRNA: the first cofactor run kept 56 Mg and 27 K at "
                         "9H8G. AGENTS.md's evaluation convention drops single-atom "
                         "ions altogether; 0 reproduces it.")
    ap.add_argument("--no-cofactors", action="store_true",
                    help="omit cofactors and ions (the pre-correction condition)")
    ap.add_argument("--strict-parent", action="store_true",
                    help="fail if the CCD one_letter_code disagrees with the ring atoms")
    ap.add_argument("--report", default="", help="build report path (default <outdir>/build_report_<n>.tsv)")
    args = ap.parse_args()

    if not Path(args.available_codes).exists():
        print(f"ERROR: {args.available_codes} does not exist. Run scripts/check_run_ccd.py\n"
              f"on the compute host first: a code the run's CCD cache lacks makes\n"
              f"json_parser raise AttributeError, and guessing the cache's contents is\n"
              f"what the first version of this script got wrong.", file=sys.stderr)
        return 2
    available = {ln.strip().upper()
                 for ln in Path(args.available_codes).read_text().split() if ln.strip()}

    ccd_one = {}
    gates = HERE / "stage1_gates" / "code_gates.tsv"
    if gates.exists():
        for row in csv.DictReader(gates.open(), delimiter="\t"):
            if row["ccd_one_letter"] != "?":
                ccd_one[row["code"]] = row["ccd_one_letter"]

    ccd_defs = Path(args.ccd_defs)
    n_heavy = heavy_atom_counts(ccd_defs)
    ccd_atoms = {}
    for f in sorted(ccd_defs.glob("*.cif")):
        try:
            block = gemmi.cif.read_string(f.read_text()).sole_block()
            ccd_atoms[f.stem.upper()] = [
                gemmi.cif.as_string(v).strip()
                for v in block.find_values("_chem_comp_atom.atom_id")
            ]
        except Exception as e:                      # noqa: BLE001
            print(f"  WARNING: unreadable CCD definition {f.name}: {e}", file=sys.stderr)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    report = []

    for pid in args.targets:
        pid = pid.lower()
        path = Path(args.refdir) / f"{pid.upper()}.cif.gz"
        if not path.exists():
            report.append({"pdb_id": pid, "status": "NO_REFERENCE"})
            continue
        st = gemmi.read_structure(str(path))
        st.setup_entities()

        rna_entities, prot_entities, dna_entities = [], [], []
        for ent in st.entities:
            if ent.entity_type != gemmi.EntityType.Polymer:
                continue
            seq = list(ent.full_sequence)
            if not seq:
                continue
            names = [s.split(",")[0] for s in seq]
            n_copies = max(1, len(ent.subchains))
            if ent.polymer_type == gemmi.PolymerType.Rna:
                rna_entities.append((ent, names, n_copies))
            elif ent.polymer_type == gemmi.PolymerType.Dna:
                dna_entities.append((ent, names, n_copies))
            elif ent.polymer_type in (gemmi.PolymerType.PeptideL,
                                      gemmi.PolymerType.PeptideD):
                prot_entities.append((ent, names, n_copies))

        if not rna_entities:
            report.append({"pdb_id": pid, "status": "NO_RNA_ENTITY"})
            continue
        if dna_entities:
            report.append({"pdb_id": pid, "status": "HAS_DNA_ENTITY_UNSUPPORTED"})
            continue

        rna_specs, unresolved, substituted, parent_conflict = [], [], [], []
        for ent, names, n_copies in rna_entities:
            letters, mods = [], []
            for i, nm in enumerate(names, start=1):
                u = nm.strip().upper()
                c = rna_letter(nm, ccd_one, ccd_atoms)
                if not c:
                    unresolved.append(nm)
                    c = "N"
                else:
                    atoms = set(ccd_atoms.get(u, ()))
                    c2 = (ccd_one.get(nm) or "").upper()
                    c3 = ring_atom_letter(atoms) if atoms else ""
                    if c2 in CANON and c3 in CANON and c2 != c3:
                        parent_conflict.append(f"{u}:{c2}!={c3}")
                letters.append(c)
                if u in CANON:
                    continue
                if u not in available:
                    substituted.append(f"{ent.name}:{i}:{u}->{c}")
                    continue
                mods.append({"modificationType": f"CCD_{nm}", "basePosition": i})
            rna_specs.append({
                "entity": ent.name, "sequence": "".join(letters),
                "mods": mods, "count": n_copies,
            })

        if unresolved:
            report.append({"pdb_id": pid,
                           "status": f"UNRESOLVED_MONOMER:{sorted(set(unresolved))[:4]}"})
            continue
        if parent_conflict and args.strict_parent:
            report.append({"pdb_id": pid,
                           "status": f"PARENT_CONFLICT:{sorted(set(parent_conflict))}"})
            continue
        if not any(s["mods"] for s in rna_specs):
            report.append({"pdb_id": pid, "status": "NO_MODIFICATION_IN_ENTITY_SEQ"})
            continue

        prot_specs = [
            {"sequence": "".join(
                (gemmi.find_tabulated_residue(n).one_letter_code or "x").upper()
                if gemmi.find_tabulated_residue(n)
                and gemmi.find_tabulated_residue(n).is_amino_acid() else "X"
                for n in names), "count": n_copies}
            for ent, names, n_copies in prot_entities
        ]

        rna_subchains = {s for ent, _, _ in rna_entities for s in ent.subchains}
        if args.no_cofactors:
            kept_multi, kept_ions, dropped_het = {}, {}, {}
        else:
            kept_multi, kept_ions, dropped_het = cofactors(st, rna_subchains, args.max_ions)

        # ---- token estimate per ARM, and the precision-band check -----------
        # runner/predict_rna.py:711 update_inference_configs changes the NUMERICAL
        # PATH by token count: above 2560 it turns off skip_amp.confidence_head and
        # serialises the diffusion sample axis, above 3840 it also turns off
        # skip_amp.sample_diffusion. A declared arm carries roughly
        # (heavy_atoms - 1) extra tokens per modification, so a target sitting near
        # a boundary can have its DECLARED arm cross it while its PARENT arm does
        # not -- a change of precision and chunking aligned exactly with the
        # treatment, which would appear in the contrast as if it were chemistry.
        # There is no flag to pin the setting, so the fix is to admit only targets
        # whose every arm lands in the same band.
        def _tokens(mods_per_entity) -> int:
            t = 0
            for s in rna_specs:
                ms = mods_per_entity.get(s["entity"], []) if mods_per_entity else []
                n_mod_atoms = sum(n_heavy.get(m["modificationType"][4:].upper(), 22)
                                  for m in ms)
                t += (len(s["sequence"]) - len(ms) + n_mod_atoms) * s["count"]
            t += sum(len(p["sequence"]) * p["count"] for p in prot_specs)
            t += sum(n_heavy.get(nm, 10) * n for nm, n in kept_multi.items())
            t += sum(kept_ions.values())
            return t

        def _band(t: int) -> str:
            return "low<=2560" if t <= 2560 else ("mid<=3840" if t <= 3840 else "high>3840")

        arm_tokens = {
            "declared": _tokens({s["entity"]: s["mods"] for s in rna_specs}),
            "parent": _tokens({}),
        }
        est = max(arm_tokens.values())
        bands = {a: _band(t) for a, t in arm_tokens.items()}
        # The estimate is close but not exact (9SDF: 1434 estimated, 1450 actual,
        # +1.1%), so an arm the estimate puts just inside a band can land outside
        # it in the real run. Refuse anything whose arms come within a margin of a
        # boundary rather than trust the estimate to the token.
        margin = max(args.band_margin_abs,
                     int(args.band_margin_frac * max(arm_tokens.values())))
        near = [f"{a}={t}" for a, t in sorted(arm_tokens.items())
                if min(abs(t - 2560), abs(t - 3840)) < margin]
        if near and len(set(bands.values())) == 1:
            report.append({
                "pdb_id": pid,
                "status": f"NEAR_PRECISION_BOUNDARY(margin={margin}):" + ";".join(near),
                "est_tokens": max(arm_tokens.values())})
            continue
        if len(set(bands.values())) > 1:
            report.append({
                "pdb_id": pid,
                "status": "ARM_PRECISION_BAND_SPLIT:" + ";".join(
                    f"{a}={t}({bands[a]})" for a, t in sorted(arm_tokens.items())),
                "est_tokens": est})
            continue
        if args.max_tokens and est > args.max_tokens:
            report.append({"pdb_id": pid, "status": f"TOO_BIG:{est}", "est_tokens": est})
            continue

        # EVERY CCD code the input references must be in the run's cache, not just
        # the modifications. The first version checked modifications only, so the
        # cofactor path emitted CCD_A1IC4 unchecked at four ribosome targets;
        # get_component_atom_array returned None and json_parser raised
        # "Cannot concatenate 'NoneType' with 'AtomArray'" after the model had
        # loaded -- eight jobs, both arms of all four.
        unbuildable = sorted({nm for nm in list(kept_multi) + list(kept_ions)
                              if nm.upper() not in available})
        if unbuildable:
            if args.drop_unbuildable_het:
                for nm in unbuildable:
                    kept_multi.pop(nm, None)
                    kept_ions.pop(nm, None)
                    dropped_het[nm] = dropped_het.get(nm, 0) + 1
            else:
                report.append({
                    "pdb_id": pid,
                    "status": f"HET_NOT_IN_CCD_CACHE:{unbuildable}",
                    "est_tokens": 0})
                continue

        het_entries = ([{"ligand": {"ligand": f"CCD_{nm}", "count": n}}
                        for nm, n in sorted(kept_multi.items())]
                       + [{"ion": {"ion": nm, "count": n}}
                          for nm, n in sorted(kept_ions.items())])

        tdir = outdir / pid
        tdir.mkdir(parents=True, exist_ok=True)
        written, n_mod = [], {}
        for arm in ("declared", "parent"):
            seqs = []
            for spec in rna_specs:
                e = {"sequence": spec["sequence"], "count": spec["count"]}
                if arm == "declared" and spec["mods"]:
                    e["modifications"] = spec["mods"]
                seqs.append({"rnaSequence": e})
            for ps in prot_specs:
                seqs.append({"proteinChain": dict(ps)})
            seqs.extend(het_entries)
            entry = {"name": f"{pid}_{arm}", "sequences": seqs}
            (tdir / f"{arm}.json").write_text(json.dumps([entry], indent=2) + "\n")
            written.append(arm)
            n_mod[arm] = sum(len(s.get("rnaSequence", {}).get("modifications", []))
                             for s in seqs)

        report.append({
            "pdb_id": pid, "status": "ok", "ref_source": "assembly1",
            "arms": ";".join(written),
            "n_rna_entities": len(rna_specs), "n_protein_entities": len(prot_specs),
            "rna_copies": sum(s["count"] for s in rna_specs),
            "protein_copies": sum(p["count"] for p in prot_specs),
            "rna_len": sum(len(s["sequence"]) * s["count"] for s in rna_specs),
            "prot_len": sum(len(p["sequence"]) * p["count"] for p in prot_specs),
            "n_mod_declared": n_mod.get("declared", 0),
            "arm_tokens": ";".join(f"{a}={t}" for a, t in sorted(arm_tokens.items())),
            "precision_band": sorted(set(bands.values()))[0],
            "cofactors_kept": ";".join(f"{k}x{v}" for k, v in sorted(kept_multi.items())),
            "ions_kept": ";".join(f"{k}x{v}" for k, v in sorted(kept_ions.items())),
            "het_dropped": ";".join(f"{k}x{v}" for k, v in sorted(dropped_het.items())),
            "n_substituted_uncovered": len(substituted),
            "substituted_positions": ";".join(substituted),
            "parent_conflict": ";".join(sorted(set(parent_conflict))),
            "est_tokens": est,
            "mod_codes": ";".join(sorted({m["modificationType"][4:]
                                          for s in rna_specs for m in s["mods"]})),
        })

    fields = ["pdb_id", "status", "ref_source", "arms", "est_tokens",
              "n_rna_entities", "n_protein_entities", "rna_copies", "protein_copies",
              "rna_len", "prot_len", "n_mod_declared", "arm_tokens", "precision_band",
              "cofactors_kept", "ions_kept", "het_dropped",
              "n_substituted_uncovered", "substituted_positions", "parent_conflict",
              "mod_codes"]
    if args.report:
        out = Path(args.report)
    else:
        n = 1
        while (outdir / f"build_report_{n}.tsv").exists():
            n += 1
        out = outdir / f"build_report_{n}.tsv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(report)
    for r in report:
        print({k: v for k, v in r.items() if v != "" and v != 0})
    print(f"\nwritten: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
