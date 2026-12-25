#!/usr/bin/env python3
"""Which modified sites get no per-residue lDDT, and why.

A modified site present in the model can fail to appear in OST's local_lddt
channel for reasons that look identical in the summary table -- the count simply
drops -- but mean different things:

  stereocheck deletion   the residue's bonds are out of tolerance against the
                         dictionary of its name, so OST REMOVES it rather than
                         scoring it badly. Comes back with --lddt-no-stereochecks.
  not a polymer residue  the component is typed non-polymer in the CCD, so OST
                         never scores it inside the chain under its own name
                         (9J5P's A1L3P). Absent from BOTH channels.
  no reference partner   the corresponding reference position is unmodelled, or
                         the chain did not map. Absent from both channels, and
                         absent for canonical neighbours too.

Running both channels and reporting per site is what distinguishes them.

    python why_unscored.py --runs <dir> --targets 9h8g 9h9i --arms declared parent
"""

import argparse
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent.parent
sys.path.insert(0, str(REPO / "benchmark"))
EXP = Path(__file__).resolve().parent.parent
CANON = {"A", "C", "G", "U"}
KEY_RE = re.compile(r"^(?P<ch>.+)\.(?P<num>-?\d+)\.(?P<icode>.*)$")


def run(model, ref, tools, nostereo):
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
             "-o", str(oj)] + flags, capture_output=True, text=True, timeout=3600)
        if p.returncode != 0 or not oj.exists():
            return None
        d = json.loads(oj.read_text())
        loc = d.get("local_lddt") or {}
        out = {}
        for k, v in loc.items():
            m = KEY_RE.match(str(k))
            if m and v is not None:
                out[(m.group("ch"), int(m.group("num")))] = float(v)
        return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--refs", default=str(EXP / "stage1_gates/refs_assembly1"))
    ap.add_argument("--targets", nargs="+", required=True)
    ap.add_argument("--arms", nargs="+", default=["declared"])
    a = ap.parse_args()

    import gemmi
    from scoring import tools
    tools.assert_environment()

    for tgt in a.targets:
        ref = None
        for cand in (Path(a.refs) / f"{tgt.upper()}.cif.gz",
                     Path(a.runs) / "modnt_scores/ostseqres_refs"
                     / f"{tgt.upper()}.ostseqres.cif"):
            if cand.exists():
                ref = cand
                break
        if ref is None:
            print(f"{tgt}: no reference", file=sys.stderr)
            continue
        for arm in a.arms:
            cifs = sorted((Path(a.runs) / f"modnt_{tgt}_{arm}" / "latest").glob(
                "*/seed_*/predictions/*_sample_*.cif"))
            if not cifs:
                print(f"{tgt} {arm}: no structures", file=sys.stderr)
                continue
            model = cifs[0]
            stx = gemmi.read_structure(str(model))
            stx.setup_entities()
            mods, allk = {}, set()
            for ch in stx[0]:
                if ch.get_polymer().check_polymer_type() != gemmi.PolymerType.Rna:
                    continue
                for r in ch:
                    allk.add((ch.name, r.seqid.num))
                    if r.name.strip().upper() not in CANON:
                        mods[(ch.name, r.seqid.num)] = r.name.strip().upper()
            st_ = run(model, ref, tools, False)
            ns = run(model, ref, tools, True)
            if st_ is None or ns is None:
                print(f"{tgt} {arm}: OST failed", file=sys.stderr)
                continue
            can = allk - set(mods)
            print(f"\n=== {tgt} {arm}  {model.name}")
            print(f"  reference {ref.name}")
            print(f"  RNA residues in model {len(allk)}, modified {len(mods)}")
            print(f"  canonical scored: stereochecked {len(can & set(st_))}/{len(can)}"
                  f", no-stereo {len(can & set(ns))}/{len(can)}")
            print(f"  {'site':16s} {'code':7s} {'stereo':>8s} {'no-stereo':>10s}  verdict")
            for k in sorted(mods, key=lambda x: (x[0], x[1])):
                s_v = st_.get(k)
                n_v = ns.get(k)
                if s_v is None and n_v is not None:
                    verdict = "stereocheck deletion"
                elif s_v is None and n_v is None:
                    verdict = "absent from both channels"
                else:
                    verdict = ""
                print(f"  {k[0] + ':' + str(k[1]):16s} {mods[k]:7s} "
                      f"{('%.4f' % s_v) if s_v is not None else '      --':>8s} "
                      f"{('%.4f' % n_v) if n_v is not None else '        --':>10s}"
                      f"  {verdict}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
