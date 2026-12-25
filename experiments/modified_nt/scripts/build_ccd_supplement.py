#!/usr/bin/env python3
"""Build a CCD supplement from OFFICIAL wwPDB component definitions.

Why not scripts/gen_custom_ccd.py: that script is for invented ligand codes. It
validates every code against `CODE_RE = ^[a-z][a-z0-9]{2}$` (gen_custom_ccd.py:53,
enforced at line 116), which rejects a real wwPDB code such as `A1I9V` or `CY5`, and
it builds geometry by generating an RDKit ETKDG conformer from SMILES. For codes that
genuinely exist at the wwPDB, the authoritative definition is better in every way:
real ideal coordinates, correct `_chem_comp.type` (so ccd.get_mol_type returns "rna"
rather than "ligand"), correct `_chem_comp.one_letter_code` (so the residue keeps its
parent base in the canonical-sequence / MSA track) and correct leaving-atom flags.

The target file is the supplement the loader already looks for:
    $NUCLEO_DATA_ROOT/ccd_cache/supplement_components_20261001.cif
(configs/configs_data.py:116, whose comment states its purpose is "wwPDB codes
released after the main CCD"). nucleo/data/core/ccd.py:72-85 merges any data block in
it whose code the main CCD lacks; that merge imposes no format restriction on the
code, and it refuses to shadow a code the main CCD already has.

This writes only the .cif. The matching .rdkit_mol.pkl must be built where the
prediction runs, with scripts/gen_ccd_cache.precompute_ccd_mol, because
ccd._custom_ccd_enabled() requires BOTH files before it merges anything -- a .cif
alone is silently ignored.
"""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--defs", default=str(HERE / "stage1_gates" / "ccd_defs"),
                    help="per-code official CCD cif files from RCSB")
    ap.add_argument("--codes", default=str(HERE / "stage1_gates" / "ccd_missing.txt"),
                    help="one code per line: the codes to add")
    ap.add_argument("--out", default=str(HERE / "stage1_gates" / "supplement_components_20261001.cif"))
    ap.add_argument("--parent-to-one-letter", action="store_true",
                    help="where _chem_comp.one_letter_code is '?' but "
                         "_chem_comp.mon_nstd_parent_comp_id names a canonical base, copy "
                         "the parent into one_letter_code. ccd.get_one_letter_code reads "
                         "ONLY one_letter_code (ccd.py:165-188), so without this the "
                         "residue's canonical-sequence/MSA position becomes 'N' "
                         "(parser.py:344-359) even though wwPDB knows its parent. This "
                         "propagates wwPDB's own annotation; it never invents one.")
    ap.add_argument("--retype-rna", default="",
                    help="comma-separated codes whose _chem_comp.type is forced to "
                         "'RNA LINKING'. For genuine in-chain modifications that wwPDB "
                         "types non-polymer: ccd.get_mol_type then says 'ligand' and "
                         "parser.add_modified_res_mask (parser.py:159-161) refuses to "
                         "flag the residue as modified, so the target silently sits on a "
                         "different treatment from the rest. Name codes explicitly; each "
                         "is logged to supplement_retyped.txt with its original type.")
    args = ap.parse_args()

    codes = [c.strip() for c in Path(args.codes).read_text().split() if c.strip()]
    blocks, missing = [], []
    for code in codes:
        p = Path(args.defs) / f"{code}.cif"
        if not p.is_file() or p.stat().st_size == 0:
            missing.append(code)
            continue
        text = p.read_text()
        # Each RCSB per-ligand file is already a single-block CIF named data_<CODE>.
        # Verify rather than assume: a wrong block name merges under the wrong key.
        first = next((ln.strip() for ln in text.splitlines() if ln.strip()), "")
        if first != f"data_{code}":
            print(f"{code}: first line is {first!r}, expected 'data_{code}'", file=sys.stderr)
            missing.append(code)
            continue
        blocks.append((code, text.rstrip() + "\n"))

    if missing:
        print(f"missing or malformed definitions: {missing}", file=sys.stderr)
        return 1

    patched, retyped = [], []
    if args.parent_to_one_letter or args.retype_rna:
        import gemmi

        def _val(blk, key: str) -> str:
            v = blk.find_value(key)
            # gemmi.cif.as_string strips ONE matching quote pair. `str.strip("'\"")`
            # is the idiom that ate the prime in `O2'` elsewhere in this experiment;
            # it is not used here even where it would be harmless (REFERENCE.md SE-26).
            return (gemmi.cif.as_string(v).strip() if v is not None else "?")

        retype = {c.strip().upper() for c in (args.retype_rna or "").split(",") if c.strip()}
        new_blocks = []
        for code, text in blocks:
            doc = gemmi.cif.read_string(text)
            blk = doc.sole_block()
            changed = False
            one = _val(blk, "_chem_comp.one_letter_code")
            par = _val(blk, "_chem_comp.mon_nstd_parent_comp_id")
            if args.parent_to_one_letter and one in ("?", "", ".") and par in ("A", "C", "G", "U"):
                blk.set_pair("_chem_comp.one_letter_code", par)
                patched.append(f"{code}:?->{par}")
                changed = True
            if code.upper() in retype:
                # wwPDB types some genuine IN-CHAIN modifications as non-polymer.
                # ccd.get_mol_type then returns "ligand", and
                # parser.add_modified_res_mask (nucleo/data/core/parser.py:159-161)
                # EXCLUDES mol_type == "ligand", so the residue is never flagged as a
                # modified residue by the model's own bookkeeping -- while still being
                # built into the backbone and tokenised per atom. A target carrying
                # such a code is therefore not on the same treatment as the others.
                # Re-typing is a deliberate, logged correction of the annotation, made
                # only for codes named explicitly on the command line, never in bulk.
                old_t = _val(blk, "_chem_comp.type")
                blk.set_pair("_chem_comp.type", "'RNA LINKING'")
                retyped.append(f"{code}:{old_t!r}->'RNA LINKING'")
                changed = True
            if changed:
                text = doc.as_string()
            new_blocks.append(text.rstrip() + "\n")
        blocks = list(zip([c for c, _ in blocks], new_blocks))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("#\n".join(t for _, t in blocks))
    if patched:
        print(f"one_letter_code set from mon_nstd_parent_comp_id: {patched}")
        (out.parent / "supplement_patched_one_letter.txt").write_text("\n".join(patched) + "\n")
    if retyped:
        print(f"_chem_comp.type forced to 'RNA LINKING': {retyped}")
        (out.parent / "supplement_retyped.txt").write_text("\n".join(retyped) + "\n")

    # Parse it back with the same reader the loader uses, so a format error is caught
    # here and not at featurisation time.
    from biotite.structure.io import pdbx
    cif = pdbx.CIFFile.read(str(out))
    got = list(cif.keys())
    print(f"written: {out}")
    print(f"blocks: {len(got)} -> {got}")
    bad = [c for c in codes if c not in got]
    if bad:
        print(f"ERROR: codes absent after re-reading: {bad}", file=sys.stderr)
        return 1
    # report what each will resolve to once merged
    for code in got:
        blk = cif[code]["chem_comp"]
        t = blk["type"].as_item()
        one = blk["one_letter_code"].as_item() if "one_letter_code" in blk else "?"
        n_at = len(cif[code]["chem_comp_atom"]["atom_id"].as_array())
        print(f"  {code:6s} type={t!r:20s} one_letter={one!r:4s} atoms={n_at}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
