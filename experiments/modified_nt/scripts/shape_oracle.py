#!/usr/bin/env python3
"""The shape oracle: how much per-residue lDDT a PERFECT internal-geometry fix buys.

This is the gate on the whole RNAcoder steering idea, and it needs no GPU and no
RNAcoder. Latent steering through an encoder whose pooled output is invariant to
rigid motion can only reshape a residue internally, never move it. So
the most such a method can ever buy is the lDDT difference between Nucleo's residue
and a residue with PERFECT internal geometry at Nucleo's placement. If that
difference is inside the noise, no latent method can produce a detectable result and
nothing further should be built.

Two grafts, per modified residue, both scored against the INTACT deposited reference
(finding F1: the shared-atom references strip the modification-specific atoms that
are the entire point here, so they are the wrong instrument for this contrast):

  shape    reference residue's internal geometry, Kabsch-superposed onto the
           PREDICTED residue by their shared atoms -> perfect shape, predicted
           placement. This is the ceiling for any placement-blind method.

  place    predicted residue's internal geometry, moved to the REFERENCE residue's
           frame -> predicted shape, perfect placement. The complementary half.

Reading: if `shape` is close to `declared`, the deficit is positional and steering
cannot help. If `place` is close to `declared`, the deficit is internal and there is
headroom. Both are measured in the endpoint's own units, per residue.

Model-to-reference residue correspondence is ASSERTED, not assumed: the mapping is
accepted only if the modified-residue names agree at every mapped position. A
mismatch aborts the target rather than grafting the wrong residue.
"""

import argparse
import json
import re
import statistics as st
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))
EXP = Path(__file__).resolve().parent.parent
CANON = {"A", "C", "G", "U"}

# Backbone and sugar. The superposition is anchored here and these atoms are NEVER
# grafted, so the covalent links to the flanking residues survive.
#
# Grafting a whole residue -- as the first version did -- moves its O3' and P while
# the neighbours keep Nucleo's coordinates, which breaks the backbone bonds. OST's
# stereochecked lDDT then REMOVES the residue, and it comes back as exactly 0.000.
# That is what the first run reported (declared 0.899 -> grafted 0.000 at 9S1D C.18,
# every atom moved by 0.44 A on average) and it is a measurement artefact of the
# graft, not a property of the geometry.
ANCHOR = {"P", "OP1", "OP2", "O1P", "O2P", "O5'", "C5'", "C4'", "O4'",
          "C3'", "O3'", "C2'", "O2'", "C1'"}
KEY_RE = re.compile(r"^(?P<ch>.+)\.(?P<num>-?\d+)\.(?P<icode>.*)$")


def rna_chains(stx):
    import gemmi
    return [ch for ch in stx[0]
            if ch.get_polymer().check_polymer_type() == gemmi.PolymerType.Rna]


def polymer_residues(ch):
    """Ordered polymer residues of a chain, excluding waters/ions/ligands."""
    out = []
    for r in ch:
        nm = r.name.strip().upper()
        if nm in ("HOH", "WAT"):
            continue
        if nm in CANON or any(a.name == "O2'" for a in r) or any(
                a.name == "C1'" for a in r):
            out.append(r)
    return out


def map_chain(model_ch, ref_chs):
    """Reference chain whose polymer residue names match the model's, in order.

    Returns (ref_chain, index_map) or (None, None). index_map takes a model
    residue's position in its polymer list to the reference residue object.
    """
    m_res = polymer_residues(model_ch)
    m_names = [r.name.strip().upper() for r in m_res]
    best = (None, None, -1)
    for rc in ref_chs:
        r_res = polymer_residues(rc)
        r_names = [r.name.strip().upper() for r in r_res]
        n = min(len(m_names), len(r_names))
        if n == 0:
            continue
        agree = sum(1 for i in range(n) if m_names[i] == r_names[i])
        if agree > best[2]:
            best = (rc, r_res, agree)
    rc, r_res, agree = best
    if rc is None:
        return None, None
    n = min(len(m_res), len(r_res))
    frac = agree / n if n else 0.0
    return (rc, {i: r_res[i] for i in range(n)}, frac)


def kabsch(P, Q):
    """Rotation+translation taking P onto Q (both (N,3) numpy)."""
    import numpy as np
    Pc, Qc = P.mean(0), Q.mean(0)
    H = (P - Pc).T @ (Q - Qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, Qc - R @ Pc


def local_lddt(model, ref, tools, nostereo: bool = False):
    """Per-residue lDDT. nostereo=True disables the stereochemistry filter, which
    otherwise REMOVES a residue with out-of-tolerance bonds instead of penalising
    it -- turning a failed graft or a failed rectification into an absence."""
    with tempfile.TemporaryDirectory() as td:
        oj = Path(td) / "o.json"
        flags = list(tools.OST_BASE_FLAGS) + ["--local-lddt"]
        if nostereo:
            flags.append("--lddt-no-stereochecks")
        p = subprocess.run(
            [tools.OST_BIN, "compare-structures", "-m", str(model), "-r", str(ref),
             "-o", str(oj)] + flags, capture_output=True, text=True, timeout=3600)
        if p.returncode != 0 or not oj.exists():
            return None, (p.stderr or p.stdout)[-300:]
        d = json.loads(oj.read_text())
        loc = d.get("local_lddt") or {}
        out = {}
        for k, v in loc.items():
            mm = KEY_RE.match(str(k))
            if mm and v is not None:
                out[(mm.group("ch"), int(mm.group("num")))] = float(v)
        return out, None


def main():
    import gemmi
    import numpy as np

    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--refs", default=str(EXP / "stage1_gates/refs_assembly1"))
    ap.add_argument("--targets", nargs="+", required=True)
    ap.add_argument("--arm", default="declared")
    ap.add_argument("--per-arm", type=int, default=5)
    ap.add_argument("--min-name-agreement", type=float, default=0.95)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    from scoring import tools
    tools.assert_environment()
    runs = Path(a.runs)
    rows = []

    for tgt in a.targets:
        ref_path = Path(a.refs) / f"{tgt.upper()}.cif.gz"
        if not ref_path.exists():
            print(f"{tgt}: no reference", file=sys.stderr); continue
        d = runs / f"modnt_{tgt}_{a.arm}" / "latest"
        cifs = sorted(d.glob("*/seed_*/predictions/*_sample_*.cif"))[:a.per_arm]
        if not cifs:
            print(f"{tgt}: no {a.arm} structures", file=sys.stderr); continue

        print(f"\n=== {tgt}")
        for cif in cifs:
            mdl = gemmi.read_structure(str(cif)); mdl.setup_entities()
            ref = gemmi.read_structure(str(ref_path)); ref.setup_entities()
            ref_rna = rna_chains(ref)

            # model modified sites and their reference counterparts
            sites = []          # (chain, resnum, model_residue, ref_residue)
            ok = True
            for mc in rna_chains(mdl):
                rc, imap, frac = map_chain(mc, ref_rna)
                if rc is None:
                    continue
                if frac < a.min_name_agreement:
                    print(f"  {cif.name}: chain {mc.name} maps to {rc.name} with only "
                          f"{frac:.2f} name agreement; ABORTING this target",
                          file=sys.stderr)
                    ok = False
                    break
                for i, r in enumerate(polymer_residues(mc)):
                    nm = r.name.strip().upper()
                    if nm in CANON or i not in imap:
                        continue
                    rr = imap[i]
                    if rr.name.strip().upper() != nm:
                        print(f"  {cif.name}: {mc.name}.{r.seqid.num} is {nm} but "
                              f"reference has {rr.name}; ABORTING", file=sys.stderr)
                        ok = False
                        break
                    sites.append((mc.name, r.seqid.num, r, rr))
                if not ok:
                    break
            if not ok or not sites:
                break

            base, err = local_lddt(cif, ref_path, tools)
            base_ns, _ = local_lddt(cif, ref_path, tools, nostereo=True)
            if base is None:
                print(f"  {cif.name}: OST failed: {err}", file=sys.stderr); continue

            variants = {}
            for mode in ("shape", "place"):
                g = gemmi.read_structure(str(cif)); g.setup_entities()
                gmap = {(c.name, r.seqid.num): r for c in g[0] for r in c}
                moved = 0
                for chn, num, mres, rres in sites:
                    tgt_res = gmap.get((chn, num))
                    if tgt_res is None:
                        continue
                    shared = [at.name for at in mres
                              if rres.find_atom(at.name, "*") is not None]
                    anchor = [n for n in shared if n in ANCHOR]
                    if len(anchor) < 4:
                        continue
                    # superpose on the ANCHOR atoms only
                    P = np.array([[rres.find_atom(n, "*").pos.x,
                                   rres.find_atom(n, "*").pos.y,
                                   rres.find_atom(n, "*").pos.z] for n in anchor])
                    Q = np.array([[mres.find_atom(n, "*").pos.x,
                                   mres.find_atom(n, "*").pos.y,
                                   mres.find_atom(n, "*").pos.z] for n in anchor])
                    if mode == "shape":
                        # reference shape -> predicted placement
                        R, t = kabsch(P, Q)
                        src = rres
                    else:
                        # predicted shape -> reference placement
                        R, t = kabsch(Q, P)
                        src = mres
                    new = {}
                    for at in src:
                        v = np.array([at.pos.x, at.pos.y, at.pos.z])
                        w = R @ v + t
                        new[at.name] = gemmi.Position(*w)
                    for at in tgt_res:
                        # shape: graft base + modification only, keep the backbone.
                        # place: the whole residue has to move, so the backbone
                        # bonds necessarily break -- that variant is only readable
                        # on the no-stereo channel, and is labelled as such.
                        if at.name in new and (mode == "place"
                                               or at.name not in ANCHOR):
                            at.pos = new[at.name]
                    moved += 1
                with tempfile.TemporaryDirectory() as td:
                    gp = Path(td) / f"{mode}.cif"
                    g.setup_entities()
                    g.make_mmcif_document().write_file(str(gp))
                    vv, e2 = local_lddt(gp, ref_path, tools)
                    ns, _ = local_lddt(gp, ref_path, tools, nostereo=True)
                variants[mode] = (vv, moved, e2, ns)

            keys = [(c, n) for c, n, _, _ in sites]
            def at_sites(dd):
                vals = [dd[k] for k in keys if k in dd] if dd else []
                return (st.mean(vals) if vals else None), len(vals)

            b, nb = at_sites(base)
            sh, nsh = at_sites(variants["shape"][0])
            pl, npl = at_sites(variants["place"][0])
            bn, nbn = at_sites(base_ns)
            shn, nshn = at_sites(variants["shape"][3])
            pln, npln = at_sites(variants["place"][3])
            rows.append({
                "target": tgt, "structure": cif.name, "n_sites": len(keys),
                "declared_at_sites": b, "n_scored_declared": nb,
                "shape_oracle": sh, "n_scored_shape": nsh,
                "place_oracle": pl, "n_scored_place": npl,
                "headroom_shape": (None if (sh is None or b is None) else sh - b),
                "headroom_place": (None if (pl is None or b is None) else pl - b),
                "declared_nostereo": bn, "shape_nostereo": shn, "place_nostereo": pln,
                "n_scored_declared_ns": nbn, "n_scored_shape_ns": nshn,
                "n_scored_place_ns": npln,
                "headroom_shape_ns": (None if (shn is None or bn is None) else shn - bn),
                "headroom_place_ns": (None if (pln is None or bn is None) else pln - bn),
                # F6 gate: a variant scoring fewer sites than declared had residues
                # REMOVED by the stereocheck, so its mean is over a different set.
                "equal_n_scored": (nb == nsh == npl),
            })
            print(f"  {cif.name[-28:]:28s} declared {fmt(b)} ({nb}/{len(keys)})  "
                  f"shape {fmt(sh)} ({nsh})  place {fmt(pl)} ({npl})  "
                  f"headroom shape {fmt(rows[-1]['headroom_shape'], sign=True)} "
                  f"place {fmt(rows[-1]['headroom_place'], sign=True)}")

    if not rows:
        print("no rows", file=sys.stderr); return 1
    import csv
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print(f"\nwritten: {a.out}")

    print("\n== THE GATE: can a placement-blind method move the endpoint? ==")
    print(f"{'target':7s} {'n':>3s} {'declared':>9s} {'shape':>9s} {'place':>9s} "
          f"{'headroom':>9s} {'sd':>7s}  verdict")
    for tgt in a.targets:
        g = [r for r in rows if r["target"] == tgt
             and r["headroom_shape"] is not None]
        if not g:
            continue
        hs = [r["headroom_shape"] for r in g]
        sd = st.stdev([r["declared_at_sites"] for r in g]) if len(g) > 1 else float("nan")
        mh = st.mean(hs)
        verdict = ("headroom exceeds noise" if (mh == mh and sd == sd and mh > 2 * sd)
                   else "inside noise: steering cannot be detected")
        print(f"{tgt:7s} {len(g):3d} "
              f"{st.mean([r['declared_at_sites'] for r in g]):9.4f} "
              f"{st.mean([r['shape_oracle'] for r in g]):9.4f} "
              f"{st.mean([r['place_oracle'] for r in g]):9.4f} "
              f"{mh:+9.4f} {sd:7.4f}  {verdict}")
        eq = sum(1 for r in g if r["equal_n_scored"])
        if eq != len(g):
            print(f"{'':7s}     WARNING: only {eq}/{len(g)} structures scored the same "
                  f"number of sites in every variant; stereochecks removed residues, "
                  f"so those means are over different sets")
        gn = [r for r in g if r["headroom_shape_ns"] is not None]
        if gn:
            print(f"{'':7s} ns  {st.mean([r['declared_nostereo'] for r in gn]):9.4f} "
                  f"{st.mean([r['shape_nostereo'] for r in gn]):9.4f} "
                  f"{st.mean([r['place_nostereo'] for r in gn]):9.4f} "
                  f"{st.mean([r['headroom_shape_ns'] for r in gn]):+9.4f} "
                  f"{'':7s}  no-stereo channel (place is only readable here)")
    print("\nshape = perfect internal geometry at predicted placement: the CEILING for")
    print("any method whose latent is invariant to rigid motion. place = perfect")
    print("placement with predicted geometry. Scored against the INTACT reference.")
    return 0


def fmt(v, sign=False):
    if v is None:
        return "    n/a"
    return (f"{v:+.4f}" if sign else f"{v:.4f}")


if __name__ == "__main__":
    raise SystemExit(main())
