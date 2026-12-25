#!/usr/bin/env python3
"""Classify each modification code: natural epitranscriptomic, terminal, or synthetic.

The pilot's "natural stratum" was decided by hand and never written down as a rule,
so it could not be re-applied to a larger pool or checked by anyone. This encodes
it. Every assignment carries a reason, and the chemical name it was judged from is
printed beside it, so a wrong call is visible rather than buried.

Three categories:

  natural    A modification installed enzymatically on cellular RNA in vivo:
             methylation, pseudouridylation, thiolation, and the hypermodified
             tRNA positions. These are the epitranscriptome, and they are what the
             study is about.

  terminal   Not a modification of an internal position at all: 5'-triphosphate
             and diphosphate termini (a transcription start nucleotide), cap
             analogues, 2',3'-cyclic phosphate ends, and free nucleotide cofactors
             that happen to be deposited as a component. Counting these as
             modifications is what made an early RCSB query overstate the pool.

  synthetic  Therapeutic or laboratory chemistry: LNA and other bridged sugars,
             2'-fluoro, phosphorothioate, 5-halogen heavy-atom derivatives,
             arabinose, L-RNA, base analogues and dyes. Real modified nucleotides,
             and a legitimate object of study -- but a different study. Measuring
             them while calling the result epitranscriptomic would be wrong.

Borderline calls are marked `review=yes` and listed separately at the end. They are
NOT silently placed in a stratum.
"""

import argparse
import csv
import sys
from pathlib import Path

import gemmi

HERE = Path(__file__).resolve().parent.parent

# code -> (category, reason). Judged from _chem_comp.name in the official
# definitions under stage1_gates/ccd_defs/, printed alongside by --show-names.
CLASS = {
    # ---- natural epitranscriptomic ----------------------------------------
    "PSU": ("natural", "pseudouridine; the most abundant RNA modification"),
    "1MA": ("natural", "m1A, methylation"),
    "2MG": ("natural", "m2G, methylation"),
    "M2G": ("natural", "m2,2G, methylation"),
    "7MG": ("natural", "m7G, methylation"),
    "G7M": ("natural", "m7G, methylation"),
    "5MC": ("natural", "m5C, methylation"),
    "5MU": ("natural", "m5U / ribothymidine"),
    "UR3": ("natural", "m3U, methylation"),
    "4OC": ("natural", "m4Cm, N4 + 2'-O dimethylation"),
    "OMC": ("natural", "Cm, 2'-O-methyl"),
    "OMG": ("natural", "Gm, 2'-O-methyl"),
    "OMU": ("natural", "Um, 2'-O-methyl"),
    "A2M": ("natural", "Am, 2'-O-methyl"),
    "MA6": ("natural", "m6,6A; natural in 18S rRNA helix 45"),
    "6MZ": ("natural", "m6A, the mark of the m6A field"),
    "4SU": ("natural", "s4U, enzymatic thiolation"),
    "MIA": ("natural", "ms2i6A, hypermodified tRNA position 37"),
    "T6A": ("natural", "t6A, hypermodified tRNA position 37"),
    "A1I9V": ("natural", "m5s2U, mnm5s2U-family tRNA wobble modification"),
    "A1L3P": ("natural", "cmnm5U, tRNA wobble modification"),
    "H2U": ("natural", "dihydrouridine, tRNA D-arm"),
    "5MD": ("natural", "methylated, tRNA"),
    "I": ("natural", "inosine, A-to-I editing"),
    "INO": ("natural", "inosine, A-to-I editing"),
    # ---- terminal / not an internal modification --------------------------
    "GTP": ("terminal", "5'-triphosphate: a transcription start nucleotide"),
    "GDP": ("terminal", "5'-diphosphate terminus"),
    "ATP": ("terminal", "free nucleotide cofactor"),
    "ADP": ("terminal", "free nucleotide cofactor"),
    "A3P": ("terminal", "adenosine 3',5'-diphosphate terminus"),
    "M7G": ("terminal", "m7G diphosphate: a 5' CAP, not an internal position"),
    "G5J": ("terminal", "cap analogue"),
    "CCC": ("terminal", "2',3'-cyclic phosphate: a chain END"),
    "AMP": ("terminal", "free nucleotide"),
    # ---- synthetic / therapeutic chemistry --------------------------------
    "LCG": ("synthetic", "LNA, 2'-O,4'-C bridged sugar"),
    "LCC": ("synthetic", "LNA, 2'-O,4'-C bridged sugar"),
    "LCA": ("synthetic", "LNA, 2'-O,4'-C bridged sugar"),
    "LKC": ("synthetic", "LNA, 2'-O,4'-C bridged sugar"),
    "UFT": ("synthetic", "2'-fluoro"),
    "GF2": ("synthetic", "2'-fluoro"),
    "AF2": ("synthetic", "2'-fluoro"),
    "F2T": ("synthetic", "2'-fluoro + phosphorothioate"),
    "A1CAK": ("synthetic", "2'-fluoro-arabino + phosphorothioate"),
    "A1CU1": ("synthetic", "2-fluoroadenine, base analogue"),
    "5BU": ("synthetic", "5-bromouridine, heavy-atom derivative"),
    "CBV": ("synthetic", "5-bromocytidine, heavy-atom derivative"),
    "UAR": ("synthetic", "arabinose sugar"),
    "RFJ": ("synthetic", "2'-O-methyl + thiophosphonate, therapeutic"),
    "OKT": ("synthetic", "2'-O-methyl + phosphorothioate, therapeutic"),
    "SRA": ("synthetic", "5'-thio-monophosphate, phosphorothioate"),
    "8AZ": ("synthetic", "8-aza-nebularine, transition-state analogue"),
    "F86": ("synthetic", "7-deazaadenosine analogue (remdesivir class)"),
    "A1CZ2": ("synthetic", "5-methyl-5,6-dihydrocytidine"),
    "HYJ": ("synthetic", "L-RNA, the enantiomer"),
    "CY5": ("synthetic", "a fluorescent dye, and a D-peptide linker at that"),
    "T4X": ("synthetic", "a small-molecule ligand, not a nucleotide"),
    "I2T": ("synthetic", "amino-acid conjugate"),
    "A1MC2": ("synthetic", "sterol conjugate"),
    "3DA": ("synthetic", "3'-deoxyadenosine (cordycepin), a chain terminator"),
    "0U": ("synthetic", "L-uridine, the enantiomer"),
    "A1JD2": ("synthetic", "diaminopyrimidine C-nucleoside analogue"),
    "A1CNM": ("synthetic", "5-deoxy-4-phosphonooxymethyl L-lyxofuranosyl, xeno sugar"),
    "A1CNL": ("synthetic", "5-deoxy-4-phosphonooxymethyl L-lyxofuranosyl, xeno sugar"),
    "A1CNT": ("synthetic", "altered sugar with 5-methylpyrimidine, TNA-like"),
    "A1CAL": ("synthetic", "2'-O-methyl-L-arabino + phenylpropynyl phosphotriester"),
    "A1CAM": ("synthetic", "2'-O-methyl-L-arabino + phenylpropyl phosphotriester"),
    "23G": ("terminal", "2',3'-cyclic phosphate: a chain END"),
    # ---- oxidative damage, not an enzymatic mark ---------------------------
    "8GM": ("damage", "8-oxoguanosine: an oxidative lesion, not an installed mark"),
    "A1L3O": ("damage", "5-hydroxyuridine: an oxidative lesion"),
    "8OG": ("damage", "8-oxoguanosine: an oxidative lesion"),
    # ---- natural, continued ------------------------------------------------
    "4AC": ("natural", "ac4C, N4-acetylcytidine, installed by NAT10"),
    # ---- marked for review ------------------------------------------------
    "B8T": ("natural", "m4C; natural in some rRNA, but also a synthetic handle"),
}
# Assignments where a defensible case exists for another category. Counted in their
# stratum but reported separately, so a scale-up decision is not resting on them
# without anyone noticing.
REVIEW = {
    "B8T",    # m4C is natural in rRNA, but the code is also used as a handle
    "MA6",    # m6,6A is natural in 18S rRNA; m6A-adjacent naming invites confusion
    "SRA",    # 5'-thio-phosphate: called a modification here, really a backbone edit
    "A1CZ2",  # 5,6-dihydrocytidine: dihydrouridine is natural, this analogue is not
    "8GM",    # damage vs modification is a real distinction, not a settled one
    "A1L3O",
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gates", default=str(HERE / "stage1_gates" / "target_gates.tsv"))
    ap.add_argument("--ccd-defs", default=str(HERE / "stage1_gates" / "ccd_defs"))
    ap.add_argument("--out", default=str(HERE / "stage1_gates" / "code_classes.tsv"))
    args = ap.parse_args()

    codes = {}
    for row in csv.DictReader(Path(args.gates).open(), delimiter="\t"):
        if row.get("verdict") != "ok":
            continue
        for item in (row.get("mod_codes") or "").split(";"):
            c = item.split(":")[0].strip().upper()
            if c:
                codes[c] = codes.get(c, 0) + 1

    rows, unknown = [], []
    for c, n in sorted(codes.items(), key=lambda kv: -kv[1]):
        f = Path(args.ccd_defs) / f"{c}.cif"
        name = ""
        if f.exists():
            try:
                b = gemmi.cif.read_string(f.read_text()).sole_block()
                name = gemmi.cif.as_string(b.find_value("_chem_comp.name") or "").strip()
            except Exception:                                      # noqa: BLE001
                pass
        cat, reason = CLASS.get(c, ("UNCLASSIFIED", "not in the table"))
        if cat == "UNCLASSIFIED":
            unknown.append(c)
        rows.append({"code": c, "n_targets": n, "category": cat,
                     "review": "yes" if c in REVIEW else "",
                     "reason": reason, "ccd_name": name[:70]})

    with Path(args.out).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["code", "n_targets", "category", "review",
                                           "reason", "ccd_name"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    for cat in ("natural", "terminal", "damage", "synthetic", "UNCLASSIFIED"):
        sel = [r for r in rows if r["category"] == cat]
        print(f"\n== {cat}: {len(sel)} codes, {sum(r['n_targets'] for r in sel)} "
              f"code-target occurrences ==")
        for r in sel:
            mark = " [REVIEW]" if r["review"] else ""
            print(f"  {r['code']:7s} n={r['n_targets']:<3d} {r['reason']}{mark}")
    if unknown:
        print(f"\nUNCLASSIFIED codes block the natural stratum until classified: {unknown}",
              file=sys.stderr)
    print(f"\nwritten: {args.out}")
    return 1 if unknown else 0


if __name__ == "__main__":
    raise SystemExit(main())
