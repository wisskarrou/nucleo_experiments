#!/usr/bin/env python3
"""Per-residue lDDT at modified vs canonical sites, for the arms already on disk.

--per-arm limits how many of each arm's structures are scored. The structures are
taken in sorted path order, so a small value is ONE SEED: --per-arm 5 is seed 101
samples 0-4, not a sample of the five seeds. Use 25 for a result.

Modified sites are identified by RESIDUE NAME IN THE REFERENCE -- any residue in
an RNA chain whose name is not A/C/G/U. That deliberately avoids mapping the
input JSON's 1-based basePosition onto the reference's author numbering, which is
a separate source of error; the reference's own non-canonical names are the
ground truth for where the modifications are.

Without --shared-refs both arms are scored against the same intact deposited
reference, which answers Q1 (modified vs canonical sites, within an arm). With
--shared-refs each arm is scored against the variant whose naming matches it,
which answers Q2 (declared vs parent at the same positions); see
build_shared_ref.py for why Q2 needs that and why it is readable only on the
no-stereocheck channel.

At a modified position the parent arm holds a canonical residue while the
reference may hold the modified one, so OST's chemical mapping can drop it rather
than score it. Means over "the modified sites" are therefore only differenceable
between arms if the arms scored the SAME sites, which this script checks by
comparing the residue KEYS each arm scored, not their counts -- one residue
dropped from each arm nets to zero on a count. A target whose arms disagree is
marked paired=False, reported, and left out of the by-arm summary.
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


def local_lddt(model, ref, tools, nostereo=False):
    with tempfile.TemporaryDirectory() as td:
        oj = Path(td) / "o.json"
        flags = list(tools.OST_BASE_FLAGS) + ["--local-lddt"]
        if nostereo:
            flags.append("--lddt-no-stereochecks")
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
    ap.add_argument("--condition", default="", choices=["", "msa"],
                    help="which MSA condition's runs to read: '' = the MSA-free series "
                         "(modnt_<target>_<arm>), 'msa' = the series with alignments "
                         "(modnt_<target>_<arm>_msa). One condition per sweep: the two "
                         "are never mixed, and this also selects the declared-arm run "
                         "the modified-site positions are read from.")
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
    ap.add_argument("--no-stereochecks", action="store_true",
                    help="score on the no-stereocheck lDDT channel. Required with "
                         "--shared-refs: the stereochecked channel validates each "
                         "residue against the dictionary of whatever it is named, "
                         "so renaming a residue to its canonical parent changes "
                         "which residues are REMOVED (not penalised) and the two "
                         "arms end up averaged over different residue sets. See "
                         "build_shared_ref.py and CONTEXT.md trap 5.")
    a = ap.parse_args()

    from scoring import tools
    tools.assert_environment()
    channel = "lddt_no_stereochecks" if a.no_stereochecks else "lddt_stereochecked"
    print(f"channel: {channel}")
    if a.shared_refs and not a.no_stereochecks:
        # Not a style preference: with shared references the arms are scored
        # against differently NAMED copies of the same atoms, and the
        # stereochecked channel removes a different residue set from each.
        print("refusing --shared-refs on the stereochecked channel: the two arms "
              "would be averaged over different residue sets. Pass "
              "--no-stereochecks, or run without --shared-refs.", file=sys.stderr)
        return 1
    runs = Path(a.runs)
    # "" or "_msa"; appended to every run directory name below.
    suffix = f"_{a.condition}" if a.condition else ""
    # Targets whose two shared-atom variants do not cover the same residues even
    # with stereochecks off have no paired contrast at all; build_shared_ref.py
    # records them rather than letting the arms be averaged over different sets.
    q2_blocked = {}
    if a.shared_refs:
        rp = Path(a.shared_refs) / "shared_ref_report.tsv"
        if not rp.exists():
            print(f"no {rp}: run build_shared_ref.py --verify-ost first",
                  file=sys.stderr)
            return 1
        with open(rp) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                flag = (row.get("q2_usable") or "").strip().lower()
                if flag == "false":
                    q2_blocked[row["target"].upper()] = row.get(
                        "q2_unusable_reason", "")
                elif flag != "true":
                    # Blank means the build ran without --verify-ost, so nothing
                    # established that the two variants cover the same residues.
                    # Treating that as usable is how an unverified reference gets
                    # scored.
                    print(f"{rp}: {row['target']} has no q2_usable verdict; "
                          f"rebuild with --verify-ost", file=sys.stderr)
                    return 1
    rows, all_structs = [], []
    paired_ok, paired_ok_detail = {}, {}
    diag_shown = False

    for tgt in a.targets:
        # A SEQRES-reconciled reference (ost_seqres_patch.py) sits beside the
        # deposited one under its own name, so the table records which was used.
        ref = None
        for cand in (Path(a.refs) / f"{tgt.upper()}.cif.gz",
                     Path(a.refs) / f"{tgt.upper()}.ostseqres.cif"):
            if cand.exists():
                ref = cand
                break
        if ref is None:
            print(f"{tgt}: no reference under {a.refs}", file=sys.stderr); continue
        sites = ref_sites(ref)
        ref_mods = sorted({v for v in sites.values() if v not in CANON})
        # modified positions in MODEL numbering, from the declared arm
        # Same condition as the arms below: reading the modified-site positions from
        # the MSA-free declared run while scoring MSA arms would silently cross the
        # two conditions in the experiment's headline metric.
        dec = sorted((runs / f"modnt_{tgt}_declared{suffix}" / "latest").glob(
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

        if tgt.upper() in q2_blocked:
            print(f"  skipped for the shared-atom contrast: "
                  f"{q2_blocked[tgt.upper()]}", file=sys.stderr)
            continue
        scored_keys = {arm: set() for arm in a.arms}
        paired_ok[tgt] = True
        for arm in a.arms:
            ref_for_arm = ref
            if a.shared_refs:
                variant = "shared_mod" if arm == "declared" else "shared_canon"
                cand = Path(a.shared_refs) / f"{tgt.upper()}.{variant}.cif"
                if not cand.exists():
                    print(f"  {arm}: no shared reference {cand}", file=sys.stderr)
                    continue
                ref_for_arm = cand
            d = runs / f"modnt_{tgt}_{arm}{suffix}" / "latest"
            cifs = sorted(d.glob("*/seed_*/predictions/*_sample_*.cif"))[:a.per_arm]
            if not cifs:
                print(f"  {arm}: no structures under {d}", file=sys.stderr); continue
            per_struct_mod, per_struct_can, n_mod_scored = [], [], []
            structs = []
            for c in cifs:
                res, err = local_lddt(c, ref_for_arm, tools,
                                      nostereo=a.no_stereochecks)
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
                if not cc:
                    # No canonical residue scored at all: the RNA chains did not
                    # chem-map. Averaging NaN in turns the whole arm's mean into
                    # NaN while n_struct still counts the structure.
                    print(f"  {arm}: no canonical residue scored for {c.name}; "
                          f"dropped", file=sys.stderr)
                    continue
                if m:
                    per_struct_mod.append(st.mean(m))
                per_struct_can.append(st.mean(cc))
                n_mod_scored.append(len(m))
                scored_keys[arm].update(k for k in flat if k in mod_keys)
                pl = per_residue_plddt(c)
                pl_m = [v for k, v in pl.items() if k in mod_keys]
                pl_c = [v for k, v in pl.items() if k in can_keys]
                conf = confidence_for(c)
                structs.append({
                    "target": tgt, "arm": arm, "channel": channel,
                    "reference": Path(ref_for_arm).name, "structure": c.name,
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
            if len(set(n_mod_scored)) > 1:
                # Structures within one arm scored different numbers of modified
                # sites, so this arm's own mean is over a shifting set.
                print(f"  {arm}: modified sites scored varies across structures "
                      f"{sorted(set(n_mod_scored))}", file=sys.stderr)
            mm = st.mean(per_struct_mod) if per_struct_mod else None
            cm = st.mean(per_struct_can)
            rows.append({
                "target": tgt, "arm": arm, "channel": channel,
                "n_struct": len(per_struct_can),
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

        # THE PAIRED CHECK. Both arms are averaged over "the modified sites", so
        # they have to BE the same sites. Equal counts are not enough: one residue
        # dropped from each arm nets to zero. This is the check the docstring
        # promised and the one whose absence let a 12-of-16 parent mean be
        # differenced against a 16-of-16 declared mean.
        sets = {arm: ks for arm, ks in scored_keys.items() if ks}
        if len(sets) == len(a.arms) and len({frozenset(v) for v in sets.values()}) > 1:
            paired_ok[tgt] = False
            bits = []
            for i, x in enumerate(a.arms):
                for y in a.arms[i + 1:]:
                    only_x = sorted(sets[x] - sets[y])[:6]
                    only_y = sorted(sets[y] - sets[x])[:6]
                    bits.append(f"only in {x} {only_x}; only in {y} {only_y}")
            paired_ok_detail[tgt] = "; ".join(bits)
            print(f"  NOT PAIRED: {paired_ok_detail[tgt]}", file=sys.stderr)
        for r in rows:
            if r["target"] == tgt:
                r["paired"] = paired_ok.get(tgt, True)
        for r in all_structs:
            if r["target"] == tgt:
                r["paired"] = paired_ok.get(tgt, True)

    unpaired = sorted(t for t, v in paired_ok.items() if not v)
    if unpaired:
        print("\n== modified sites NOT scored over the same residues in both arms ==")
        for t in unpaired:
            print(f"  {t}: {paired_ok_detail[t]}")
        print("  A modified-site mean for these targets is taken over a different\n"
              "  residue set in each arm, so the arms cannot be differenced. Their\n"
              "  rows carry paired=False and are excluded from the by-arm summary.")

    if not rows:
        print("no rows produced", file=sys.stderr); return 1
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
        if r["delta_mod_minus_can"] is not None and r.get("paired", True):
            by_arm[r["arm"]].append(r["delta_mod_minus_can"])
    for arm, v in by_arm.items():
        sd = st.stdev(v) if len(v) > 1 else float("nan")
        print(f"  {arm:9s} mean {st.mean(v):+.4f}  sd {sd:.4f}  n={len(v)} targets")
    print("\nNOTE: confounded by position -- modifications sit at conserved, often")
    print("buried sites. A difference here is not by itself a chemistry effect.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
