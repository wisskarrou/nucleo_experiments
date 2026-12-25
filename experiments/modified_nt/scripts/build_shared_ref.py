#!/usr/bin/env python3
"""Shared-atom references, so declared and parent can be compared at all.

THE PROBLEM. Both arms are scored against the deposited reference, which contains
each modified residue with ALL its atoms. lDDT is reference-centric: it counts
reference atom pairs whose distance the model reproduces. The parent model, by
construction, does not contain the modification's extra atoms -- 2MG's CM2, T6A's
whole threonylcarbamoyl arm -- so every reference pair involving those atoms is
unsatisfiable for parent and satisfiable for declared. The parent arm is penalised
for atoms it was never given. That mechanism alone can produce the entire
"declaring the modification helps" gap, which is why that finding is not
interpretable against the raw reference.

THE FIX. Reduce each modified residue in the reference to the atoms it SHARES with
its canonical parent base, so both arms are scored over an identical reference
atom set. Coordinates are untouched; only atoms are removed.

Residue naming then has to be handled, or OST's chemical mapping sees a mismatch
at every modified position. Two references are written, with IDENTICAL atoms and
coordinates, differing only in the names at modified positions:

    <ID>.shared_mod.cif     modified names kept  (2MG)  -> score the DECLARED arm
    <ID>.shared_canon.cif   names set to parent  (G)    -> score the PARENT arm

Each arm is scored against the reference whose naming matches its own, over the
same atom set, so the two lDDTs are directly comparable. The alternative -- one
reference for both -- forces a name mismatch on one arm and reintroduces the
asymmetry this script exists to remove.

    python build_shared_ref.py --refs <dir> --out <dir> [--targets 9S1D ...]
"""

import argparse
import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))
EXP = Path(__file__).resolve().parent.parent
CANON = {"A", "C", "G", "U"}


def canonical_atom_names(letter, ccd):
    """Heavy-atom names of a canonical RNA nucleotide, from the CCD."""
    arr = ccd.get_component_atom_array(letter, keep_leaving_atoms=True,
                                       keep_hydrogens=False)
    if arr is None:
        raise RuntimeError(f"CCD has no component {letter!r}")
    return {str(n) for n in arr.atom_name}


def parent_letter(code, ccd, table):
    """Canonical base a modified code derives from."""
    if code in CANON:
        return code
    if code in table:
        return table[code]
    # mon_nstd_parent_comp_id, then ring atoms, mirroring build_inputs
    arr = ccd.get_component_atom_array(code, keep_leaving_atoms=True,
                                       keep_hydrogens=False)
    if arr is None:
        return None
    names = {str(n) for n in arr.atom_name}
    # purine vs pyrimidine by ring atoms; A/G by O6/N2, C/U by N4/O4
    if "N9" in names:
        return "G" if ("O6" in names or "N2" in names) else "A"
    if "N1" in names:
        return "C" if "N4" in names else "U"
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", default=str(EXP / "stage1_gates/refs_assembly1"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--targets", nargs="+", required=True)
    ap.add_argument("--parent-map", default=str(EXP / "stage1_gates/code_gates.tsv"),
                    help="TSV with columns code,parent_letter if available")
    a = ap.parse_args()

    import gemmi
    from nucleo.data.core import ccd

    table = {}
    pm = Path(a.parent_map)
    if pm.exists():
        with open(pm) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                c = (row.get("code") or "").strip().upper()
                p = (row.get("parent_letter") or row.get("one_letter") or "").strip().upper()
                if c and p in CANON:
                    table[c] = p

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    canon_atoms = {L: canonical_atom_names(L, ccd) for L in sorted(CANON)}
    report = []

    for tgt in a.targets:
        src = Path(a.refs) / f"{tgt.upper()}.cif.gz"
        if not src.exists():
            print(f"{tgt}: no reference at {src}", file=sys.stderr); continue

        for variant in ("shared_mod", "shared_canon"):
            stx = gemmi.read_structure(str(src))
            stx.setup_entities()
            n_mod = n_removed = 0
            unresolved = []
            for ch in stx[0]:
                if ch.get_polymer().check_polymer_type() != gemmi.PolymerType.Rna:
                    continue
                for r in ch:
                    code = r.name.strip().upper()
                    if code in CANON:
                        continue
                    L = parent_letter(code, ccd, table)
                    if L is None:
                        unresolved.append(code)
                        continue
                    keep = canon_atoms[L]
                    before = len(r)
                    # delete atoms the canonical parent does not have
                    for at in [x.name for x in r if x.name not in keep]:
                        while r.find_atom(at, "*") is not None:
                            r.remove_atom(at, "*", gemmi.Element("X"))
                    n_removed += before - len(r)
                    n_mod += 1
                    if variant == "shared_canon":
                        r.name = L
            if unresolved:
                print(f"{tgt}: unresolved parent for {sorted(set(unresolved))}; "
                      f"those residues were left whole", file=sys.stderr)
            dst = out / f"{tgt.upper()}.{variant}.cif"
            stx.setup_entities()
            doc = stx.make_mmcif_document()
            doc.write_file(str(dst))
            report.append({"target": tgt.upper(), "variant": variant,
                           "n_modified_residues": n_mod,
                           "n_atoms_removed": n_removed,
                           "unresolved": ";".join(sorted(set(unresolved))),
                           "path": str(dst)})
            print(f"{tgt} {variant:13s} {n_mod:3d} modified residues, "
                  f"{n_removed:4d} atoms removed -> {dst.name}")

    rp = out / "shared_ref_report.tsv"
    with open(rp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(report[0]), delimiter="\t")
        w.writeheader(); w.writerows(report)
    print(f"\nwritten: {rp}")

    # The two variants must differ ONLY in residue names: same atoms, same coords.
    print("\n== check: variants differ only in naming ==")
    for tgt in a.targets:
        f1 = out / f"{tgt.upper()}.shared_mod.cif"
        f2 = out / f"{tgt.upper()}.shared_canon.cif"
        if not (f1.exists() and f2.exists()):
            continue
        import gemmi as g
        s1, s2 = g.read_structure(str(f1)), g.read_structure(str(f2))
        a1 = [(c.name, r.seqid.num, at.name, round(at.pos.x, 3), round(at.pos.y, 3),
               round(at.pos.z, 3)) for c in s1[0] for r in c for at in r]
        a2 = [(c.name, r.seqid.num, at.name, round(at.pos.x, 3), round(at.pos.y, 3),
               round(at.pos.z, 3)) for c in s2[0] for r in c for at in r]
        same = a1 == a2
        print(f"  {tgt}: {len(a1)} atoms, identical atoms+coords: {same}")
        if not same:
            print(f"    FAIL -- the arms would not be scored over the same set",
                  file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
