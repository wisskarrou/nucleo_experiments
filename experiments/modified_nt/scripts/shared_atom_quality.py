#!/usr/bin/env python3
"""How well are a modified residue's OWN atoms built, over the atoms both arms have?

Q2's per-residue lDDT answers a different question than it looks like it does. OST
scores a residue by the distances from its atoms to every reference atom within
the inclusion radius (15 A here), so a per-residue value is mostly about whether
the NEIGHBOURHOOD is reproduced; a residue built perfectly but placed wrongly
scores badly, and the reverse. To ask how well the residue itself is
reconstructed, the measurement has to be per ATOM and restricted to that
residue's own atoms.

It also has to be restricted to the atoms both arms can have. A modification's
extra atoms -- 2MG's CM2, T6A's threonylcarbamoyl arm -- occupy positions the
parent arm has no atom for, by construction. Scoring them would compare the
declared arm against something the parent arm was never given, which is the
artefact the shared-atom references exist to remove.

Two restrictions, therefore:

  reference   the SHARED-ATOM reference, whose modified residues have been
              reduced to the atoms shared with the canonical parent, so no
              reference pair involves a modification-specific atom.
  atom set    only atom names scored in BOTH arms at that site. The intersection
              is taken per site, not per residue type, so a site where one arm
              lost an atom does not quietly contribute a different atom set.

Reported per target: mean per-atom lDDT over the modified residues' shared atoms,
each arm, and the difference. Backbone and base are also split out, since a
modification that perturbs only the base would otherwise be diluted by a
well-placed phosphate.

    python shared_atom_quality.py --runs <dir> --shared-refs <dir> \\
        --targets 9s1d 11zj 13fn 9sfq 9sdf --per-arm 25 --out <tsv>
"""

import argparse
import csv
import json
import re
import statistics as st
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))
EXP = Path(__file__).resolve().parent.parent
CANON = {"A", "C", "G", "U"}

# Ribose and phosphate: everything that is not the base. A modification on the
# base should not be averaged away against a correctly placed backbone.
BACKBONE = {"OP3", "P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'",
            "C2'", "O2'", "C1'"}

# "<chain>.<resnum>.<icode>.<atom>" -- the per-atom channel extends the
# per-residue key with the atom name.
AA_KEY = re.compile(r"^(?P<ch>.+?)\.(?P<num>-?\d+)\.(?P<icode>[^.]*)\.(?P<at>.+)$")


def aa_local_lddt(model, ref, tools, nostereo=True):
    """{(chain, resnum, atom): lddt} keyed on the MODEL, or (None, error)."""
    with tempfile.TemporaryDirectory() as td:
        oj = Path(td) / "o.json"
        flags = list(tools.OST_BASE_FLAGS) + ["--aa-local-lddt"]
        if nostereo:
            flags.append("--lddt-no-stereochecks")
        bad = tools.OST_FORBIDDEN.intersection(flags)
        if bad:
            raise RuntimeError(f"forbidden flags {bad}")
        p = subprocess.run(
            [tools.OST_BIN, "compare-structures", "-m", str(model), "-r", str(ref),
             "-o", str(oj)] + flags, capture_output=True, text=True, timeout=3600)
        if p.returncode != 0 or not oj.exists():
            last = (p.stderr or p.stdout).strip().splitlines()
            return None, (last[-1][:200] if last else "no output")
        d = json.loads(oj.read_text())
        loc = d.get("aa_local_lddt")
        if not isinstance(loc, dict) or not loc:
            return None, f"no aa_local_lddt; keys={sorted(d)}"
        out = {}
        for k, v in loc.items():
            if v is None:
                continue
            m = AA_KEY.match(str(k))
            if m:
                out[(m.group("ch"), int(m.group("num")), m.group("at"))] = float(v)
        if not out:
            return None, f"aa_local_lddt not parsed; sample={list(loc)[:4]}"
        return out, None


def model_mod_sites(path):
    import gemmi
    stx = gemmi.read_structure(str(path))
    stx.setup_entities()
    mods = {}
    for ch in stx[0]:
        if ch.get_polymer().check_polymer_type() != gemmi.PolymerType.Rna:
            continue
        for r in ch:
            nm = r.name.strip().upper()
            if nm not in CANON:
                mods[(ch.name, r.seqid.num)] = nm
    return mods


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--condition", default="", choices=["", "msa"],
                    help="which MSA condition's runs to read: '' = the MSA-free series "
                         "(modnt_<target>_<arm>), 'msa' = the series with alignments "
                         "(modnt_<target>_<arm>_msa). One condition per sweep: the two "
                         "are never mixed, and this also selects the declared-arm run "
                         "the modified-site positions are read from.")
    ap.add_argument("--shared-refs", required=True)
    ap.add_argument("--targets", nargs="+", required=True)
    ap.add_argument("--arms", nargs="+", default=["declared", "parent"])
    ap.add_argument("--per-arm", type=int, default=25)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    from scoring import tools
    tools.assert_environment()
    runs = Path(a.runs)
    # "" or "_msa"; appended to every run directory name below.
    suffix = f"_{a.condition}" if a.condition else ""

    # Targets the shared-atom build declared unusable have no paired contrast.
    blocked = set()
    rp = Path(a.shared_refs) / "shared_ref_report.tsv"
    if rp.exists():
        with open(rp) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if (row.get("q2_usable") or "").strip().lower() == "false":
                    blocked.add(row["target"].upper())

    rows, per_site_rows = [], []
    for tgt in a.targets:
        if tgt.upper() in blocked:
            print(f"{tgt}: no shared-atom contrast; skipped", file=sys.stderr)
            continue
        # Same condition as the arms below; see --condition.
        dec = sorted((runs / f"modnt_{tgt}_declared{suffix}" / "latest").glob(
            "*/seed_*/predictions/*_sample_*.cif"))
        if not dec:
            print(f"{tgt}: no declared structures", file=sys.stderr)
            continue
        mods = model_mod_sites(dec[0])
        if not mods:
            print(f"{tgt}: no modified residue in the declared model", file=sys.stderr)
            continue

        # (chain,resnum,atom) -> arm -> [values across structures]
        vals = defaultdict(lambda: defaultdict(list))
        n_struct = {}
        ok = True
        for arm in a.arms:
            variant = "shared_mod" if arm == "declared" else "shared_canon"
            ref = Path(a.shared_refs) / f"{tgt.upper()}.{variant}.cif"
            if not ref.exists():
                print(f"{tgt} {arm}: no {ref}", file=sys.stderr)
                ok = False
                break
            cifs = sorted((runs / f"modnt_{tgt}_{arm}{suffix}" / "latest").glob(
                "*/seed_*/predictions/*_sample_*.cif"))[:a.per_arm]
            if not cifs:
                print(f"{tgt} {arm}: no structures", file=sys.stderr)
                ok = False
                break
            n = 0
            for c in cifs:
                aa, err = aa_local_lddt(c, ref, tools)
                if aa is None:
                    print(f"{tgt} {arm}: OST failed on {c.name}: {err}",
                          file=sys.stderr)
                    continue
                n += 1
                for (ch, num, at), v in aa.items():
                    if (ch, num) in mods:
                        vals[(ch, num, at)][arm].append(v)
            n_struct[arm] = n
            if n == 0:
                ok = False
        if not ok:
            continue

        # THE INTERSECTION. An atom counts only where BOTH arms scored it, so the
        # modification's extra atoms -- which the parent arm has no atom for --
        # drop out, and so does any atom one arm happened to lose.
        shared = [k for k, d in vals.items() if all(d.get(arm) for arm in a.arms)]
        dropped = sorted({k[2] for k in vals if k not in shared})
        if not shared:
            print(f"{tgt}: no atom scored in both arms", file=sys.stderr)
            continue

        means = {arm: {k: st.mean(vals[k][arm]) for k in shared} for arm in a.arms}
        for part, keep in (("all", lambda at: True),
                           ("backbone", lambda at: at in BACKBONE),
                           ("base", lambda at: at not in BACKBONE)):
            ks = [k for k in shared if keep(k[2])]
            if not ks:
                continue
            row = {"target": tgt.upper(), "atoms": part, "n_sites": len(mods),
                   "n_atoms": len(ks),
                   "n_struct_declared": n_struct.get("declared"),
                   "n_struct_parent": n_struct.get("parent")}
            for arm in a.arms:
                row[f"aa_lddt_{arm}"] = st.mean([means[arm][k] for k in ks])
            if len(a.arms) == 2:
                d = [means[a.arms[0]][k] - means[a.arms[1]][k] for k in ks]
                row["delta"] = st.mean(d)
                row["delta_sd_over_atoms"] = st.stdev(d) if len(d) > 1 else ""
            rows.append(row)

        for k in sorted(shared):
            r = {"target": tgt.upper(), "chain": k[0], "resnum": k[1],
                 "code": mods[(k[0], k[1])], "atom": k[2],
                 "part": "backbone" if k[2] in BACKBONE else "base"}
            for arm in a.arms:
                r[f"aa_lddt_{arm}"] = means[arm][k]
            if len(a.arms) == 2:
                r["delta"] = means[a.arms[0]][k] - means[a.arms[1]][k]
            per_site_rows.append(r)

        tot = [r for r in rows if r["target"] == tgt.upper() and r["atoms"] == "all"][0]
        print(f"{tgt.upper():6s} {len(mods):3d} sites, {tot['n_atoms']:4d} shared atoms "
              f"(excluded from the declared arm: {dropped if dropped else 'none'})")
        for r in [x for x in rows if x["target"] == tgt.upper()]:
            print(f"   {r['atoms']:9s} n_atoms {r['n_atoms']:4d}  "
                  f"declared {r['aa_lddt_declared']:.4f}  "
                  f"parent {r['aa_lddt_parent']:.4f}  "
                  f"delta {r.get('delta', float('nan')):+.4f}")

    if not rows:
        print("no rows produced", file=sys.stderr)
        return 1
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"\nwritten: {a.out}")
    ps = Path(a.out).with_name(Path(a.out).stem + "_per_atom.tsv")
    with open(ps, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(per_site_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(per_site_rows)
    print(f"written: {ps}  ({len(per_site_rows)} atoms)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
