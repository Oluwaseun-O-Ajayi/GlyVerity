"""Acquisition summary of mzML runs: time range, scan counts, m/z range and the MS1 TIC per minute.

Used to choose a census retention-time window (void and wash excluded) before a run is
processed, and to check that two runs meant to be compared were acquired the same way.

Usage: python scripts/run_summary.py run1.mzML [run2.mzML | folder ...] [--bin 1.0]
(a folder stands for every .mzML file in it)
"""

from __future__ import annotations

import argparse
from collections import Counter

import numpy as np


def spectrum_type(s) -> str:
    """'centroid', 'profile' or 'unknown', as the file declares it (pyOpenMS versions differ)."""
    t = s.getType()
    name = getattr(t, "name", None)
    if name is None:
        name = {0: "UNKNOWN", 1: "CENTROID", 2: "PROFILE"}.get(int(t), "UNKNOWN")
    return str(name).lower()


def summarize(path: str, bin_min: float) -> None:
    import pyopenms as oms

    exp = oms.MSExperiment()
    oms.MzMLFile().load(path, exp)
    levels: Counter = Counter()
    rt1, tic1, lo, hi = [], [], np.inf, -np.inf
    kinds: Counter = Counter()
    npts, close = [], []
    for s in exp:
        levels[s.getMSLevel()] += 1
        if s.getMSLevel() != 1:
            continue
        mz, it = s.get_peaks()
        kinds[spectrum_type(s)] += 1
        npts.append(len(mz))
        if len(mz) > 2:  # share of neighbouring points closer than 0.02 Da: high in profile data
            close.append(float(np.mean(np.diff(mz) < 0.02)))
        rt1.append(s.getRT() / 60.0)
        tic1.append(float(it.sum()) if len(it) else 0.0)
        if len(mz):
            lo, hi = min(lo, float(mz.min())), max(hi, float(mz.max()))
    rt1, tic1 = np.asarray(rt1), np.asarray(tic1)
    print(f"== {path}")
    print("scans by MS level: " + ", ".join(f"MS{k} {v}" for k, v in sorted(levels.items())))
    if not len(rt1):
        print("no MS1 scans")
        return
    print(f"MS1 time {rt1.min():.2f} to {rt1.max():.2f} min; m/z {lo:.1f} to {hi:.1f}; "
          f"median MS1 spacing {np.median(np.diff(rt1)) * 60:.2f} s")
    print("MS1 spectrum type as declared: " + ", ".join(f"{k} {v}" for k, v in sorted(kinds.items()))
          + f"; median points per MS1 scan {np.median(npts):.0f}; median share of neighbouring "
          f"points < 0.02 Da apart {np.median(close) if close else float('nan'):.2f}")
    edges = np.arange(np.floor(rt1.min()), rt1.max() + bin_min, bin_min)
    idx = np.digitize(rt1, edges) - 1
    total = tic1.sum()
    print(f"MS1 TIC per {bin_min:g} min (share of run total):")
    for i in range(len(edges) - 1):
        share = tic1[idx == i].sum() / total if total else 0.0
        print(f"  {edges[i]:6.1f}  {share * 100:5.1f}%  {'#' * int(share * 200 + 0.5)}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mzml", nargs="+")
    ap.add_argument("--bin", type=float, default=1.0, help="TIC bin width in minutes")
    args = ap.parse_args()
    from pathlib import Path

    paths = []
    for p in args.mzml:
        paths += sorted(str(x) for x in Path(p).glob("*.mzML")) if Path(p).is_dir() else [p]
    if not paths:
        print("no mzML files found")
        return 1
    for p in paths:
        summarize(p, args.bin)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
