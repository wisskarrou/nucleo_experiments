#!/usr/bin/env python3
"""Stage 1: the coverage gates, run on the laptop before any GPU time.

Gate A (scoring side) is evaluated THE WAY prep.py EVALUATES IT: by loading the real
reference with `scoring.prep.load(..., is_reference=True)` and reading
`Chain.seq`, which is `one_letter(name)` with a `letter_from_atoms(residue)` fallback
(prep.py:61-62). Testing the CCD code alone overstates the failure rate badly --
the ring-atom fallback rescues most unmapped names -- so the gate needs structures.

Two distinct ways a modified residue is lost on the scoring side:
  1. it resolves to 'N'  -> align.py:232 refuses to pair it, it leaves the
     correspondence, and score.py fails every metric below 0.85 coverage/identity;
  2. it has no O2'       -> prep._is_rna_residue() is asymmetric and requires the
     2'-OH on the REFERENCE side, so the residue never enters the structure at all.
     This silently deletes 2'-deoxy and 2'-fluoro residues -- i.e. most therapeutic
     oligonucleotide chemistry -- from the reference.

Gate B (input side) is per CCD code: the input builder needs a definition whose
_chem_comp.type maps to mol_type "rna" (ccd.py:get_mol_type) and whose
one_letter_code is a canonical base, or the residue becomes a ligand token.

Outputs: stage1_gates/code_gates.tsv    (one row per CCD code)
         stage1_gates/target_gates.tsv  (one row per candidate target)
"""

import argparse
import collections
import csv
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
REPO = HERE.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))

CANON = {"A", "C", "G", "U"}
LIGAND_URL = "https://files.rcsb.org/ligands/download/{code}.cif"
ENTRY_URL = "https://files.rcsb.org/download/{pdb_id}.cif.gz"
UA = "structure-benchmark-client/1.0"


def _unquote(tok: str) -> str:
    """Strip ONE matching pair of surrounding quotes.

    `str.strip("\"'")` is wrong here: on the CIF token `"O2'"` it also eats the
    prime and yields `O2`, so every ribose 2'-oxygen silently disappears.
    """
    if len(tok) >= 2 and tok[0] == tok[-1] and tok[0] in "\"'":
        return tok[1:-1]
    return tok


def fetch(url: str, dst: Path, binary: bool = False) -> bytes | None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 0:
        return dst.read_bytes()
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        data = urllib.request.urlopen(req, timeout=120).read()
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        raise
    dst.write_bytes(data)
    time.sleep(0.1)
    return data


def parse_component(text: str) -> dict:
    out = {"type": "", "one_letter": "", "parent": "", "atoms": []}
    lines = text.splitlines()
    for i, line in enumerate(lines):
        s = line.strip()
        for key, field in (
            ("_chem_comp.type", "type"),
            ("_chem_comp.one_letter_code", "one_letter"),
            ("_chem_comp.mon_nstd_parent_comp_id", "parent"),
        ):
            if s.startswith(key):
                val = s[len(key):].strip()
                if not val and i + 1 < len(lines):
                    val = lines[i + 1].strip().rstrip(";")
                out[field] = _unquote(val.strip()).strip()
    in_loop, cols = False, []
    for line in lines:
        s = line.strip()
        if s.startswith("_chem_comp_atom."):
            cols.append(s.split(".", 1)[1].split()[0])
            in_loop = True
            continue
        if in_loop:
            if s.startswith(("#", "loop_", "_")):
                if out["atoms"]:
                    break
                continue
            parts = s.split()
            if len(parts) < len(cols):
                continue
            aid = _unquote(dict(zip(cols, parts)).get("atom_id", ""))
            if aid:
                out["atoms"].append(aid)
    return out


def mol_type_from_ccd_type(link_type: str) -> str:
    """Faithful mirror of nucleo/data/core/ccd.py:get_mol_type (lines 212-219).

    The real function tests SUBSTRINGS, not prefixes, and tests DNA before RNA.
    So "L-RNA LINKING" is classified "rna" -- the enantiomer is treated as RNA,
    which is worth knowing but is not this study's problem.
    """
    t = link_type.upper()
    if "PEPTIDE" in t and t != "PEPTIDE-LIKE":
        return "protein"
    if "DNA" in t:
        return "dna"
    if "RNA" in t:
        return "rna"
    return "ligand"


def _precheck(prep, s) -> str:
    """precheck() both returns warnings AND raises PrepError for hard failures."""
    try:
        return ";".join(prep.precheck(s, is_reference=True))[:120]
    except Exception as e:
        return f"RAISED {type(e).__name__}: {str(e)[:90]}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", default=str(HERE / "stage0_targets" / "candidates.tsv"))
    ap.add_argument("--outdir", default=str(HERE / "stage1_gates"))
    ap.add_argument("--refdir", default=str(HERE / "stage1_gates" / "refs"))
    ap.add_argument("--limit", type=int, default=0, help="only the first N passing targets")
    ap.add_argument("--composition", default="", help="rna_only | complex | '' for both")
    args = ap.parse_args()

    from scoring import prep

    outdir = Path(args.outdir)
    targets = []
    with open(args.candidates) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["verdict"] != "pass":
                continue
            if args.composition and row["composition"] != args.composition:
                continue
            targets.append(row)
    if args.limit:
        targets = targets[: args.limit]

    # ---- Gate B: per CCD code -------------------------------------------------
    codes: dict[str, int] = collections.Counter()
    for row in targets:
        for item in filter(None, row["mod_codes"].split(";")):
            c, n = item.split(":")
            codes[c] += int(n)

    code_rows = []
    comps = {}
    for code in sorted(codes):
        raw = fetch(LIGAND_URL.format(code=code), Path(args.outdir) / "ccd_defs" / f"{code}.cif")
        comp = parse_component(raw.decode()) if raw else {"type": "", "one_letter": "", "parent": "", "atoms": []}
        comps[code] = comp
        mol_type = mol_type_from_ccd_type(comp["type"])
        # get_one_letter_code (ccd.py:165-188) reads _chem_comp.one_letter_code ONLY
        # and returns None for '?'. mon_nstd_parent_comp_id is NOT consulted, so it
        # must not be used as a fallback here.
        one = (comp["one_letter"] or "").upper()
        parent = one if one and one != "?" else ""
        has_o2p = "O2'" in comp["atoms"]
        code_rows.append(dict(
            code=code, n_residues=codes[code], in_ccd=bool(raw), ccd_type=comp["type"],
            mol_type=mol_type, ccd_one_letter=parent or "?",
            nstd_parent=comp["parent"], n_atoms=len(comp["atoms"]),
            has_O2prime=has_o2p, scoring_name_maps=prep.one_letter(code),
            # B1: present in the CCD at all -- else _build_polymer_atom_array raises
            #     AttributeError on `residue.res_id[:]` (json_parser.py:293)
            b1_buildable=bool(raw),
            # B2: stays a polymer residue rather than becoming a per-atom ligand token
            b2_mol_type_rna=mol_type == "rna",
            # B3: canonical parent survives into the cano_seq / MSA track, else 'N'
            #     (parser.py:344-359)
            b3_parent_canonical=parent in CANON,
            extended_id=len(code) > 3,
        ))
    with (outdir / "code_gates.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(code_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(code_rows)

    # ---- Gate A: per target, through the repo's own reference loader ----------
    tgt_rows = []
    for i, row in enumerate(targets, 1):
        pid = row["pdb_id"].upper()
        gz = Path(args.refdir) / f"{pid}.cif.gz"
        raw = fetch(ENTRY_URL.format(pdb_id=pid), gz, binary=True)
        rec = dict(pdb_id=row["pdb_id"], composition=row["composition"],
                   resolution=row["resolution"], n_mod_deposited=int(row["n_mod"]),
                   mod_codes=row["mod_codes"])
        if raw is None:
            rec.update(load_status="NOT_FOUND", verdict="BLOCKED")
            tgt_rows.append(rec); continue
        try:
            s = prep.load(gz, is_reference=True)
        except Exception as e:  # PrepError and anything the loader raises
            rec.update(load_status=f"{type(e).__name__}: {str(e)[:80]}", verdict="BLOCKED")
            tgt_rows.append(rec); continue

        n_res = n_mod_kept = n_as_N = 0
        kept_codes, lost_codes = collections.Counter(), collections.Counter()
        for ch in s.chains:
            seq = ch.seq
            for name, letter in zip(ch.resnames, seq):
                n_res += 1
                if name.strip().upper() in CANON:
                    continue
                n_mod_kept += 1
                kept_codes[name] += 1
                if letter == "N":
                    n_as_N += 1
        # a deposited modification that never appears in the loaded chains was
        # dropped by _is_rna_residue (no O2' on the reference side)
        for item in filter(None, row["mod_codes"].split(";")):
            c, n = item.split(":")
            if kept_codes.get(c, 0) == 0:
                lost_codes[c] += int(n)

        cov_after_N = (n_res - n_as_N) / n_res if n_res else 0.0
        rec.update(
            load_status="OK", n_res_loaded=n_res, n_mod_loaded=n_mod_kept,
            n_mod_dropped_no_O2prime=sum(lost_codes.values()),
            dropped_codes=";".join(f"{c}:{n}" for c, n in sorted(lost_codes.items())),
            n_resolving_to_N=n_as_N,
            coverage_if_N_dropped=f"{cov_after_N:.4f}",
            # precheck RAISES PrepError for the hard failures (duplicate residue key,
            # etc.) rather than returning them in its list -- a target that raises
            # here would fail the same way inside score_pair, so it is BLOCKED.
            precheck=_precheck(prep, s),
            verdict="pending",
        )
        rec["verdict"] = ("BLOCKED" if (n_mod_kept == 0 or cov_after_N < 0.85
                                        or rec["precheck"].startswith("RAISED")) else "ok")
        tgt_rows.append(rec)
        if i % 20 == 0:
            print(f"  ...{i}/{len(targets)}", file=sys.stderr)

    fields = sorted({k for r in tgt_rows for k in r})
    order = ["pdb_id", "composition", "resolution", "load_status", "n_res_loaded",
             "n_mod_deposited", "n_mod_loaded", "n_mod_dropped_no_O2prime", "dropped_codes",
             "n_resolving_to_N", "coverage_if_N_dropped", "verdict", "precheck", "mod_codes"]
    fields = [f for f in order if f in fields] + [f for f in fields if f not in order]
    with (outdir / "target_gates.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader(); w.writerows(tgt_rows)

    ok = [r for r in tgt_rows if r.get("verdict") == "ok"]
    print(f"\ncodes: {len(code_rows)}")
    print(f"  B1 absent from the CCD (input build would crash): {sum(1 for r in code_rows if not r['b1_buildable'])}")
    print(f"  B2 mol_type != rna (becomes a ligand token):      {sum(1 for r in code_rows if not r['b2_mol_type_rna'])}")
    print(f"  B3 no canonical parent (cano_seq/MSA gets 'N'):   {sum(1 for r in code_rows if not r['b3_parent_canonical'])}")
    print(f"  not a ribonucleotide (no O2' in the definition):  {sum(1 for r in code_rows if not r['has_O2prime'])}")
    print(f"  clearing B1+B2+B3:                                {sum(1 for r in code_rows if r['b1_buildable'] and r['b2_mol_type_rna'] and r['b3_parent_canonical'])}")
    print(f"  extended 5-character ids:                         {sum(1 for r in code_rows if r['extended_id'])}")
    print(f"targets: {len(tgt_rows)}; clearing gate A (scoring): {len(ok)}")
    print(f"  load failed: {sum(1 for r in tgt_rows if r.get('load_status') not in ('OK', None))}")
    print(f"  all modifications dropped for want of O2': "
          f"{sum(1 for r in tgt_rows if r.get('load_status')=='OK' and r.get('n_mod_loaded')==0)}")
    print(f"  would fall below the 0.85 coverage floor: "
          f"{sum(1 for r in tgt_rows if r.get('load_status')=='OK' and float(r.get('coverage_if_N_dropped') or 1) < 0.85)}")
    print(f"written: {outdir/'code_gates.tsv'}, {outdir/'target_gates.tsv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
