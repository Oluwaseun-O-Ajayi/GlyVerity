"""Where do known glycans elute? Summed extracted-ion signal per minute for a few compositions.

For each mzML run, sums MS1 intensity within PPM of the protonated ions [M+zH]z+ (z = 1-4) of
each composition, per minute, so a census window can be set from the glycans themselves when
there is no fluorescence trace and the TIC is dominated by background.

Usage: python scripts/xic_profile.py --label ProA run1.mzML [run2.mzML | folder ...]
       [--comp Hex5HexNAc4NeuAc2 ...] [--ppm 10] [--bin 1.0]
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np

from glyverity import chemistry as ch

DEFAULT = ["Hex5HexNAc4NeuAc1", "Hex5HexNAc4NeuAc2", "Hex6HexNAc5NeuAc3", "Hex6HexNAc5NeuAc4",
           "Hex5HexNAc4", "Hex3HexNAc4dHex1"]
_RES = re.compile(r"(Hex|HexNAc|dHex|NeuAc|NeuGc)(\d+)")


def targets(comps: list[str], label: str, charges=(1, 2, 3, 4)) -> list[tuple[str, int, float]]:
    out = []
    for c in comps:
        m = ch.glycan_neutral_mass({k: int(v) for k, v in _RES.findall(c)}, label)
        for z in charges:
            out.append((c, z, ch.mz(m, z, {"H+": z})))
    return out


def profile(path: str, tg, ppm: float, bin_min: float) -> None:
    import pyopenms as oms

    exp = oms.MSExperiment()
    oms.MzMLFile().load(path, exp)
    mzs = np.array([t[2] for t in tg])
    lo, hi = mzs * (1 - ppm * 1e-6), mzs * (1 + ppm * 1e-6)
    rts, per = [], []
    for s in exp:
        if s.getMSLevel() != 1:
            continue
        mz, it = s.get_peaks()
        row = np.zeros(len(tg))
        if len(mz):
            a, b = np.searchsorted(mz, lo), np.searchsorted(mz, hi)
            cs = np.concatenate([[0.0], np.cumsum(it)])
            row = cs[b] - cs[a]
        rts.append(s.getRT() / 60.0)
        per.append(row)
    rts, per = np.asarray(rts), np.asarray(per)
    comps = sorted({t[0] for t in tg}, key=[t[0] for t in tg].index)
    by_comp = np.stack([per[:, [i for i, t in enumerate(tg) if t[0] == c]].sum(1) for c in comps], 1)
    edges = np.arange(np.floor(rts.min()), rts.max() + bin_min, bin_min)
    idx = np.digitize(rts, edges) - 1
    total = by_comp.sum()
    print(f"== {path}")
    print(f"summed protonated XIC of {len(comps)} compositions, {ppm:g} ppm; share of run total per "
          f"{bin_min:g} min; columns: all, then " + ", ".join(comps))
    for i in range(len(edges) - 1):
        v = by_comp[idx == i].sum(0)
        share = v.sum() / total if total else 0.0
        cols = " ".join(f"{x / total * 100:5.1f}" if total else "  0.0" for x in v)
        print(f"  {edges[i]:6.1f} {share * 100:5.1f}%  {'#' * int(round(share * 100))}  [{cols}]")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mzml", nargs="+")
    ap.add_argument("--label", required=True, choices=["2-AB", "ProA", "RFMS"])
    ap.add_argument("--comp", nargs="+", default=DEFAULT)
    ap.add_argument("--ppm", type=float, default=10.0)
    ap.add_argument("--bin", type=float, default=1.0)
    args = ap.parse_args()
    paths = []
    for p in args.mzml:
        paths += sorted(str(x) for x in Path(p).glob("*.mzML")) if Path(p).is_dir() else [p]
    tg = targets(args.comp, args.label)
    for p in paths:
        profile(p, tg, args.ppm, args.bin)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
