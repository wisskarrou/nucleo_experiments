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
coordinates, differing only in the naming at modified positions:

    <ID>.shared_mod.cif     modified names kept  (2MG)  -> score the DECLARED arm
    <ID>.shared_canon.cif   names set to parent  (G)    -> score the PARENT arm

Each arm is scored against the reference whose naming matches its own, over the
same atom set, so the two lDDTs are directly comparable. The alternative -- one
reference for both -- forces a name mismatch on one arm and reintroduces the
asymmetry this script exists to remove.

RENAMING IS NOT ONE FIELD. A residue's name appears in an mmCIF three times over,
and gemmi's setup_entities() rewrites none of them from the coordinates:

  * _entity_poly_seq / _entity_poly.pdbx_seq_one_letter_code -- the SEQRES, held
    on Entity.full_sequence, which is read from the input file and never
    regenerated. Renaming only the coordinate residue leaves the SEQRES saying
    2MG where _atom_site says G. OST builds the reference polymer from the SEQRES,
    so it either drops the position from the polymer (11ZJ: 0 of 2 modified sites
    scored) or refuses the file outright (9J5P: every structure failed in
    "Loading data"). Entity.full_sequence is a COPY on read in the Python
    bindings, so it has to be reassigned whole, not indexed into.
  * _chem_comp -- derived from the above, so it listed components the file no
    longer contains.
  * _atom_site.group_PDB -- a modified residue is HETATM. A canonical residue
    sitting in a polymer is ATOM, and leaving it HETATM is a second reason for a
    reader to treat it as a detached ligand.

All three are rewritten here. The variants therefore differ in naming and in the
bookkeeping that follows from naming; their atoms and coordinates are identical,
which is what the comparison requires and what the check at the end asserts.

Atom-and-coordinate equality was never sufficient as a check: it passed throughout
the period when the renamed variant could not be loaded at all. --verify-ost
scores each written reference against ITSELF, which exercises loading, chemical
mapping and the per-residue channel, and requires lDDT 1.0. Run it on a machine
with NUCLEO_OST set.

WHICH CHANNEL Q2 CAN BE READ OFF. --verify-ost also showed that sharing atoms is
not by itself enough to make the two variants cover the same residues. The
stereochecked channel validates each residue against the dictionary of whatever it
is NAMED, and renaming is exactly what the canon variant does: 11ZJ's SRA has an
arabinose sugar, so called A its deposited geometry is out of tolerance and the
residue is REMOVED rather than penalised; 9J5P's A1L3P has no standard dictionary
and is dropped while it keeps its name but scored once it is renamed. The counts
therefore differ by target and in both directions under stereochecks, and agree
exactly with stereochecks off. The declared-vs-parent contrast is read off the
no-stereocheck channel; the stereochecked numbers are reported beside it and are
not comparable between the arms.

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


def _self_lddt(path, tools, nostereo=False):
    """(global lDDT, n residues scored) for a reference scored against itself.

    A reference that loads, maps chemically and reports a per-residue channel
    gives exactly 1.0 here. Anything else means the file is not usable as a
    reference, whatever its atoms look like.
    """
    import json
    import subprocess
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        oj = Path(td) / "o.json"
        flags = list(tools.OST_BASE_FLAGS) + ["--local-lddt"]
        if nostereo:
            flags.append("--lddt-no-stereochecks")
        bad = tools.OST_FORBIDDEN.intersection(flags)
        if bad:
            raise RuntimeError(f"forbidden flags {bad}")
        p = subprocess.run(
            [tools.OST_BIN, "compare-structures", "-m", str(path), "-r", str(path),
             "-o", str(oj)] + flags,
            capture_output=True, text=True, timeout=3600)
        if p.returncode != 0 or not oj.exists():
            return None, (p.stderr or p.stdout)[-400:]
        d = json.loads(oj.read_text())
        if d.get("lddt") is None:
            return None, f"no lddt in output; keys={sorted(d)}"
        loc = d.get("local_lddt")
        if not isinstance(loc, dict) or not loc:
            # An absent or empty per-residue channel must not read as "0 residues,
            # same as the other variant": that passes a count comparison.
            return None, f"no per-residue channel; keys={sorted(d)}"
        return (float(d["lddt"]),
                frozenset(k for k, v in loc.items() if v is not None)), None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", default=str(EXP / "stage1_gates/refs_assembly1"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--targets", nargs="+", required=True)
    ap.add_argument("--parent-map", default=str(EXP / "stage1_gates/code_gates.tsv"),
                    help="TSV with columns code,parent_letter if available")
    ap.add_argument("--verify-ost", action="store_true",
                    help="score every written reference against itself and require "
                         "lDDT 1.0 with the same residue count in both variants. "
                         "Needs OST (NUCLEO_OST), so it runs on the cluster only.")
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
            # subchain -> [(label_seq, canonical letter)] for every renamed residue,
            # so the SEQRES can be brought in line with the coordinates below.
            renamed = {}
            unseqred = []
            for ch in stx[0]:
                pol = ch.get_polymer()
                if pol.check_polymer_type() != gemmi.PolymerType.Rna:
                    continue
                # The POLYMER span, not the chain. Iterating the chain swept in the
                # heteroatoms deposited under the same auth chain id -- waters, the
                # Mg and Na of 9S1D, and GUN, a free guanine sitting in its RNA
                # chain C. GUN was being read as a modified residue, stripped to
                # the atoms of a nucleotide and renamed G: a ligand rewritten as
                # part of the chain, and a fourth "modified residue" in a target
                # that has three.
                for r in pol:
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
                        if r.label_seq is None:
                            # Without a label_seq the SEQRES position is unknown and
                            # the rename cannot be carried into _entity_poly_seq.
                            # Renaming anyway is what produced an unloadable file.
                            unseqred.append(f"{ch.name}/{r.seqid.num}/{code}")
                            continue
                        renamed.setdefault(r.subchain, []).append((r.label_seq, L))
                        r.name = L
                        # a canonical residue in a polymer is ATOM, not HETATM
                        r.het_flag = "A"
            if unresolved:
                print(f"{tgt}: unresolved parent for {sorted(set(unresolved))}; "
                      f"those residues were left whole", file=sys.stderr)
            if unseqred:
                print(f"{tgt}: no label_seq for {unseqred}; not renamed, so the "
                      f"two variants would differ -- refusing to write",
                      file=sys.stderr)
                return 1

            # Carry the renames into the SEQRES. An assembly's extra copies get
            # subchain 'B-2', 'B-3'; the entity still lists only 'B'.
            if renamed:
                base = {}
                for sub, items in renamed.items():
                    base.setdefault(sub.rsplit("-", 1)[0], []).extend(items)
                for e in stx.entities:
                    if not e.full_sequence:
                        continue
                    fs = list(e.full_sequence)
                    hit = False
                    for sub in e.subchains:
                        for ls, L in base.get(sub.rsplit("-", 1)[0], []):
                            if not 1 <= ls <= len(fs):
                                print(f"{tgt}: label_seq {ls} outside the "
                                      f"{len(fs)}-residue sequence of entity "
                                      f"{e.name}", file=sys.stderr)
                                return 1
                            fs[ls - 1] = L
                            hit = True
                    if hit:
                        # full_sequence is returned by value: assign the whole list
                        e.full_sequence = fs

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

    if not report:
        print("no reference was written", file=sys.stderr)
        return 1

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

    if a.verify_ost:
        print("\n== check: each reference loads and scores (self-lDDT) ==")
        from scoring import tools
        tools.assert_environment()
        ok = True
        stereo_gap = []
        unusable = {}
        print(f"  {'target':6s} {'channel':10s} {'shared_mod':>12s} "
              f"{'shared_canon':>14s}   (residues scored; global lDDT must be 1.0)")
        for tgt in a.targets:
            for nostereo in (False, True):
                got = {}
                for variant in ("shared_mod", "shared_canon"):
                    f = out / f"{tgt.upper()}.{variant}.cif"
                    if not f.exists():
                        continue
                    res, err = _self_lddt(f, tools, nostereo=nostereo)
                    if res is None:
                        print(f"  {tgt} {variant} FAILED TO SCORE: {err}",
                              file=sys.stderr)
                        ok = False
                        continue
                    g, keys = res
                    got[variant] = keys
                    if abs(g - 1.0) > 1e-6:
                        print(f"  {tgt} {variant} self-lDDT {g:.6f}, not 1.0",
                              file=sys.stderr)
                        ok = False
                ch = "no-stereo" if nostereo else "stereochecked"
                print(f"  {tgt:6s} {ch:10s} "
                      f"{len(got.get('shared_mod', ())):12d} "
                      f"{len(got.get('shared_canon', ())):14d}")
                if len(got) != 2:
                    # A missing variant is a failure, not something to skip over.
                    print(f"  {tgt}: only {sorted(got)} could be scored on the "
                          f"{ch} channel", file=sys.stderr)
                    ok = False
                    continue
                if got["shared_mod"] == got["shared_canon"]:
                    continue
                # Sets, not sizes: one residue lost from each variant nets to zero
                # on a count comparison and leaves each arm averaged over a
                # different site.
                only_m = sorted(got["shared_mod"] - got["shared_canon"])[:6]
                only_c = sorted(got["shared_canon"] - got["shared_mod"])[:6]
                print(f"    only in shared_mod: {only_m}")
                print(f"    only in shared_canon: {only_c}")
                if nostereo:
                    # Same atoms, same coordinates, no dictionary involved -- so a
                    # difference here is not about stereochemistry. It means OST
                    # cannot score the residue as part of the polymer under its
                    # modified name at all: 9J5P's A1L3P is typed non-polymer in the
                    # CCD and is dropped from shared_mod, while renamed it is scored.
                    # The two arms would then be averaged over different residues,
                    # so this TARGET has no shared-atom contrast. The files are
                    # still written -- they are not wrong -- and the target is
                    # recorded as unusable for Q2 rather than silently compared.
                    print(f"  {tgt}: {len(got['shared_mod'])} vs "
                          f"{len(got['shared_canon'])} residues scored with "
                          f"stereochecks off, and the sets differ -- no "
                          f"shared-atom contrast is available for this target")
                    unusable[tgt.upper()] = (
                        f"{len(got['shared_mod'])} vs {len(got['shared_canon'])} "
                        f"residues scored with stereochecks off; only in "
                        f"shared_mod {only_m}, only in shared_canon {only_c}")
                else:
                    stereo_gap.append((tgt, len(got["shared_mod"]),
                                       len(got["shared_canon"])))
        if stereo_gap:
            # NOT a defect in the file, and not fixable by sharing atoms. The
            # stereochecked channel validates each residue against the dictionary
            # of whatever it is NAMED, and renaming is the whole point of the canon
            # variant: 11ZJ's SRA carries an arabinose sugar, so once it is called
            # A its deposited geometry is out of tolerance for A and the residue is
            # REMOVED rather than penalised (CONTEXT.md trap 5). 9J5P goes the other
            # way -- A1L3P is typed non-polymer in the CCD and is dropped from
            # shared_mod, while renamed it is scored. Either way the variants cover different
            # residue sets, so Q2 cannot be read off the stereochecked channel.
            print("\n  stereochecked residue counts differ:")
            for tgt, m, c in stereo_gap:
                print(f"    {tgt}: shared_mod {m}, shared_canon {c} ({c - m:+d})")
            print("  Renaming changes which dictionary each residue is checked "
                  "against, so the stereochecked channel removes a different set in\n"
                  "  each variant. Read the declared-vs-parent contrast off the "
                  "no-stereocheck channel, where the counts above agree.")
        if not ok:
            print("\nFAIL -- a reference does not load or does not self-score 1.0 "
                  "against itself", file=sys.stderr)
            return 1
        for r in report:
            why = unusable.get(r["target"])
            r["q2_usable"] = not why
            r["q2_unusable_reason"] = why or ""
        if unusable:
            print("\n  NO shared-atom contrast for: "
                  + ", ".join(sorted(unusable))
                  + "\n  (written, and marked q2_usable=False in the report; "
                    "per_residue_sweep.py skips these under --shared-refs)")
        print("\n  all references load and self-score 1.0; "
              f"{sum(1 for r in report if r.get('q2_usable', True)) // 2} of "
              f"{len(report) // 2} targets have both variants over the same "
              "residues with stereochecks off")

    rp = out / "shared_ref_report.tsv"
    keys = ["target", "variant", "n_modified_residues", "n_atoms_removed",
            "unresolved", "q2_usable", "q2_unusable_reason", "path"]
    with open(rp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in report:
            r.setdefault("q2_usable", "")
            r.setdefault("q2_unusable_reason", "")
            w.writerow(r)
    print(f"\nwritten: {rp}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
