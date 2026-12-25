#!/usr/bin/env python3
"""Per-residue lDDT at modified vs canonical sites, for the arms already on disk.

PROTOTYPE. Uses a subset of each arm's structures (--per-arm) for speed; the
full sweep is the same code with --per-arm 25.

Modified sites are identified by RESIDUE NAME IN THE REFERENCE -- any residue in
an RNA chain whose name is not A/C/G/U. That deliberately avoids mapping the
input JSON's 1-based basePosition onto the reference's author numbering, which is
a separate source of error; the reference's own non-canonical names are the
ground truth for where the modifications are.

Both arms are scored against the SAME, unmodified-reference. For the parent arm
the modified positions hold a canonical residue while the reference holds the
modified one, so those residues may be dropped by OST's chemical mapping rather
than scored. The script reports how many of the modified sites were scored in
each arm; if the parent arm loses them, the paired comparison at those sites is
not available and the script says so instead of comparing different residue sets.
"""

import argparse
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
CANON = {"A", "C", "G", "U"}
EXP = Path(__file__).resolve().parent.parent


def ref_sites(ref_path):
    """(chain, resnum) -> resname, for RNA residues of the reference."""
    import gemmi
    st_ = gemmi.read_structure(str(ref_path))
    st_.setup_entities()
    out = {}
    for ch in st_[0]:
        for r in ch:
            nm = r.name.strip().upper()
            # RNA if it has a ribose O2' or is a canonical base
            if nm in CANON or any(a.name == "O2'" for a in r):
                out[(ch.name, r.seqid.num)] = nm
    return out


def local_lddt(model, ref, tools):
    with tempfile.TemporaryDirectory() as td:
        oj = Path(td) / "o.json"
        flags = list(tools.OST_BASE_FLAGS) + ["--local-lddt"]
        bad = tools.OST_FORBIDDEN.intersection(flags)
        if bad:
            raise RuntimeError(f"forbidden flags {bad}")
        p = subprocess.run(
            [tools.OST_BIN, "compare-structures", "-m", str(model), "-r", str(ref),
             "-o", str(oj)] + flags,
            capture_output=True, text=True, timeout=3600)
        if p.returncode != 0 or not oj.exists():
            return None, (p.stderr or p.stdout)[-400:]
        return json.loads(oj.read_text()), None


KEY_RE = re.compile(r"^(?P<ch>.+)\.(?P<num>-?\d+)\.(?P<icode>.*)$")


def flatten(d):
    """OST 2.11.1 local_lddt -> {(chain, resnum): value}.

    The channel is a FLAT dict keyed "<chain>.<resnum>.<icode>", e.g. 'A.1.': 0.924,
    and it is keyed on the MODEL, not the reference. That is what makes the
    model-side classification below correct.
    """
    loc = d.get("local_lddt")
    out = {}
    if isinstance(loc, dict):
        for k, v in loc.items():
            m = KEY_RE.match(str(k))
            if m and v is not None:
                out[(m.group("ch"), int(m.group("num")))] = float(v)
    return out


def model_mod_sites(model_path):
    """(chain, resnum) of non-canonical RNA residues IN THE MODEL.

    Taken from the declared arm and reused for parent: both arms are built from
    the same input JSON, so chain names and residue numbers coincide, and the
    parent arm holds a canonical residue at exactly these keys. This sidesteps
    mapping the reference's author numbering onto the model's, which is a
    separate source of error.
    """
    import gemmi
    stx = gemmi.read_structure(str(model_path))
    stx.setup_entities()
    mods, allr = set(), set()
    for ch in stx[0]:
        # RNA POLYMER chains only. Keying on "has an O2'" instead swept in SFG --
        # sinefungin, a ligand in its own chain D of 9J5P -- and counted it as a
        # modified nucleotide, because it carries a ribose. A cofactor in a protein
        # pocket is not a modified residue and its lDDT says nothing about this
        # question.
        if ch.get_polymer().check_polymer_type() != gemmi.PolymerType.Rna:
            continue
        for r in ch:
            nm = r.name.strip().upper()
            allr.add((ch.name, r.seqid.num))
            if nm not in CANON:
                mods.add((ch.name, r.seqid.num))
    return mods, allr


def per_residue_plddt(model_path):
    """{(chain, resnum): mean per-atom pLDDT} for RNA chains, from B-factors.

    predict_rna.py writes per-atom pLDDT into the B-factor column. The scale is
    detected rather than assumed: the summary JSON reports plddt on 0-100 while
    some writers use 0-1, and silently mixing the two would make the confidence
    numbers meaningless while still looking plausible.
    """
    import gemmi
    stx = gemmi.read_structure(str(model_path))
    stx.setup_entities()
    vals, out = [], {}
    for ch in stx[0]:
        if ch.get_polymer().check_polymer_type() != gemmi.PolymerType.Rna:
            continue
        for r in ch:
            b = [at.b_iso for at in r]
            if b:
                out[(ch.name, r.seqid.num)] = sum(b) / len(b)
                vals.extend(b)
    if vals and max(vals) <= 1.5:          # written on 0-1, report on 0-100
        out = {k: v * 100.0 for k, v in out.items()}
    return out


def confidence_for(cif: Path):
    """The summary-confidence JSON beside a predicted structure.

    9s1d_declared_seed_102_sample_0.cif
      -> 9s1d_declared_seed_102_summary_confidence_sample_0.json
    """
    m = re.search(r"^(?P<pre>.+)_sample_(?P<n>\d+)\.cif$", cif.name)
    if not m:
        return {}
    j = cif.with_name(f"{m.group('pre')}_summary_confidence_sample_{m.group('n')}.json")
    if not j.exists():
        return {}
    try:
        return json.loads(j.read_text())
    except Exception:
        return {}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--refs", default=str(EXP / "stage1_gates/refs_assembly1"))
    ap.add_argument("--targets", nargs="+", required=True)
    ap.add_argument("--arms", nargs="+", default=["declared", "parent"])
    ap.add_argument("--per-arm", type=int, default=5)
    ap.add_argument("--out", required=True)
    ap.add_argument("--shared-refs", default="",
                    help="directory of shared-atom references from "
                         "build_shared_ref.py. With it, the declared arm is scored "
                         "against <ID>.shared_mod.cif and the parent arm against "
                         "<ID>.shared_canon.cif -- identical atoms and coordinates, "
                         "names matched to each arm -- so the parent arm is no "
                         "longer penalised for atoms it was never given. Without "
                         "it, both arms are scored against the raw reference and "
                         "the declared-parent difference is not interpretable.")
    a = ap.parse_args()

    from scoring import tools
    tools.assert_environment()
    runs = Path(a.runs)
    rows, all_structs = [], []
    diag_shown = False

    for tgt in a.targets:
        ref = Path(a.refs) / f"{tgt.upper()}.cif.gz"
        if not ref.exists():
            print(f"{tgt}: no reference at {ref}", file=sys.stderr); continue
        sites = ref_sites(ref)
        ref_mods = sorted({v for v in sites.values() if v not in CANON})
        # modified positions in MODEL numbering, from the declared arm
        dec = sorted((runs / f"modnt_{tgt}_declared" / "latest").glob(
            "*/seed_*/predictions/*_sample_*.cif"))
        if not dec:
            print(f"{tgt}: no declared structures; skipping", file=sys.stderr)
            continue
        mod_keys, all_keys = model_mod_sites(dec[0])
        can_keys = all_keys - mod_keys
        print(f"\n=== {tgt}: reference {len(sites)} RNA residues, modified codes "
              f"{ref_mods}; declared model carries {len(mod_keys)} modified of "
              f"{len(all_keys)} residues")
        if not mod_keys:
            print(f"{tgt}: declared model has no non-canonical residue; skipping",
                  file=sys.stderr)
            continue

        for arm in a.arms:
            ref_for_arm = ref
            if a.shared_refs:
                variant = "shared_mod" if arm == "declared" else "shared_canon"
                cand = Path(a.shared_refs) / f"{tgt.upper()}.{variant}.cif"
                if not cand.exists():
                    print(f"  {arm}: no shared reference {cand}", file=sys.stderr)
                    continue
                ref_for_arm = cand
            d = runs / f"modnt_{tgt}_{arm}" / "latest"
            cifs = sorted(d.glob("*/seed_*/predictions/*_sample_*.cif"))[:a.per_arm]
            if not cifs:
                print(f"  {arm}: no structures under {d}", file=sys.stderr); continue
            per_struct_mod, per_struct_can, n_mod_scored = [], [], []
            structs = []
            for c in cifs:
                res, err = local_lddt(c, ref_for_arm, tools)
                if res is None:
                    print(f"  {arm}: OST failed on {c.name}: {err}", file=sys.stderr)
                    continue
                flat = flatten(res)
                if not flat and not diag_shown:
                    print(f"  local_lddt not parsed. keys={sorted(res)} "
                          f"sample={str(res.get('local_lddt'))[:400]}", file=sys.stderr)
                    diag_shown = True
                    return 1
                m = [v for k, v in flat.items() if k in mod_keys]
                cc = [v for k, v in flat.items() if k in can_keys]
                if m:
                    per_struct_mod.append(st.mean(m))
                per_struct_can.append(st.mean(cc) if cc else float("nan"))
                n_mod_scored.append(len(m))
                pl = per_residue_plddt(c)
                pl_m = [v for k, v in pl.items() if k in mod_keys]
                pl_c = [v for k, v in pl.items() if k in can_keys]
                conf = confidence_for(c)
                structs.append({
                    "target": tgt, "arm": arm, "structure": c.name,
                    "plddt": conf.get("plddt"),
                    "ranking_score": conf.get("ranking_score"),
                    "gpde": conf.get("gpde"),
                    "n_mod_scored": len(m),
                    "lddt_modified": (st.mean(m) if m else None),
                    "lddt_canonical": (st.mean(cc) if cc else None),
                    "delta": ((st.mean(m) - st.mean(cc)) if (m and cc) else None),
                    "plddt_modified": (st.mean(pl_m) if pl_m else None),
                    "plddt_canonical": (st.mean(pl_c) if pl_c else None),
                    "plddt_delta": ((st.mean(pl_m) - st.mean(pl_c))
                                    if (pl_m and pl_c) else None),
                })
            all_structs.extend(structs)
            if not per_struct_can:
                continue
            mm = st.mean(per_struct_mod) if per_struct_mod else None
            cm = st.mean(per_struct_can)
            rows.append({
                "target": tgt, "arm": arm, "n_struct": len(per_struct_can),
                "reference": Path(ref_for_arm).name,
                "n_mod_sites_ref": len(mod_keys),
                "n_mod_sites_scored": (st.mean(n_mod_scored) if n_mod_scored else 0),
                "lddt_modified": mm, "lddt_canonical": cm,
                "delta_mod_minus_can": (None if mm is None else mm - cm),
            })
            print(f"  {arm:9s} n={len(per_struct_can):2d}  "
                  f"modified {('%.4f' % mm) if mm is not None else '   n/a'} "
                  f"({st.mean(n_mod_scored):.1f}/{len(mod_keys)} sites scored)  "
                  f"canonical {cm:.4f}  "
                  f"delta {('%+.4f' % (mm - cm)) if mm is not None else 'n/a'}")

    if not rows:
        print("no rows produced", file=sys.stderr); return 1
    import csv
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print(f"\nwritten: {a.out}")

    if all_structs:
        ps = Path(a.out).with_name(Path(a.out).stem + "_per_structure.tsv")
        with open(ps, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_structs[0]), delimiter="\t")
            w.writeheader(); w.writerows(all_structs)
        print(f"written: {ps}  ({len(all_structs)} structures)")

        # Nucleo ships a top-N chosen by ranking_score (runner/dumper.py:247), so
        # "what a user gets" and "how the model behaves" are different questions.
        # Scoring every structure makes both free: selection is an aggregation.
        for key in ("ranking_score", "plddt"):
            print(f"\n== top-5 by {key} vs all structures ==")
            print(f"{'target':7s} {'arm':9s} {'all-25 delta':>13s} {'top5 delta':>11s} "
                  f"{'all-25 mod':>11s} {'top5 mod':>9s}")
            for tgt in a.targets:
                for arm in a.arms:
                    g = [r for r in all_structs if r["target"] == tgt and r["arm"] == arm
                         and r["delta"] is not None and r.get(key) is not None]
                    if len(g) < 5:
                        continue
                    top = sorted(g, key=lambda r: -r[key])[:5]
                    print(f"{tgt:7s} {arm:9s} "
                          f"{st.mean([r['delta'] for r in g]):+13.4f} "
                          f"{st.mean([r['delta'] for r in top]):+11.4f} "
                          f"{st.mean([r['lddt_modified'] for r in g]):11.4f} "
                          f"{st.mean([r['lddt_modified'] for r in top]):9.4f}")

    print("\n== per-atom pLDDT (B-factors) at modified vs canonical sites ==")
    print("   Does the model KNOW it is uncertain there, or is it confidently wrong?")
    print(f"{'target':7s} {'arm':9s} {'pLDDT mod':>10s} {'pLDDT can':>10s} "
          f"{'pLDDT d':>8s} {'lDDT d':>8s}  reading")
    for tgt in a.targets:
        for arm in a.arms:
            g = [r for r in all_structs if r["target"] == tgt and r["arm"] == arm
                 and r["plddt_delta"] is not None and r["delta"] is not None]
            if not g:
                continue
            pd = st.mean([r["plddt_delta"] for r in g])
            ld = st.mean([r["delta"] for r in g])
            # lDDT is 0-1, pLDDT 0-100: compare on the same scale
            reading = ("confidently wrong" if (ld < -0.05 and pd > -5.0)
                       else "knows it is unsure" if (ld < -0.05 and pd <= -5.0)
                       else "no large deficit")
            print(f"{tgt:7s} {arm:9s} "
                  f"{st.mean([r['plddt_modified'] for r in g]):10.2f} "
                  f"{st.mean([r['plddt_canonical'] for r in g]):10.2f} "
                  f"{pd:+8.2f} {ld:+8.4f}  {reading}")

    print("\n== modified - canonical, by arm ==")
    by_arm = defaultdict(list)
    for r in rows:
        if r["delta_mod_minus_can"] is not None:
            by_arm[r["arm"]].append(r["delta_mod_minus_can"])
    for arm, v in by_arm.items():
        sd = st.stdev(v) if len(v) > 1 else float("nan")
        print(f"  {arm:9s} mean {st.mean(v):+.4f}  sd {sd:.4f}  n={len(v)} targets")
    print("\nNOTE: confounded by position -- modifications sit at conserved, often")
    print("buried sites. A difference here is not by itself a chemistry effect.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
