"""Print the raw points of MS1 scans in an m/z range near a retention time.

Used to see what a file calls a centroid: one point per ion, or a cluster of points per ion.
For each of the N MS1 scans nearest RT it prints every point between MZ_LO and MZ_HI, and the
gaps between neighbouring points in ppm.

With --collapse, identical m/z values are summed first (the profile of a stacked-slice
spectrum, as GlyVerity sees it before peak picking), and --sum adds the N scans together.

Usage: python scripts/peek_spectrum.py run.mzML RT_MIN MZ_LO MZ_HI [--scans 3] [--collapse] [--sum]
"""

from __future__ import annotations

import argparse

import numpy as np


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mzml")
    ap.add_argument("rt", type=float, help="retention time (min)")
    ap.add_argument("lo", type=float)
    ap.add_argument("hi", type=float)
    ap.add_argument("--scans", type=int, default=3)
    ap.add_argument("--collapse", action="store_true", help="sum identical m/z values first")
    ap.add_argument("--sum", action="store_true", help="add the scans together (implies --collapse)")
    args = ap.parse_args()
    import pyopenms as oms

    from glyverity.features import collapse_grid

    exp = oms.MSExperiment()
    oms.MzMLFile().load(args.mzml, exp)
    ms1 = [s for s in exp if s.getMSLevel() == 1]
    rts = np.array([s.getRT() / 60.0 for s in ms1])
    picks = sorted(np.argsort(np.abs(rts - args.rt))[: args.scans])
    blocks = [(f"scan {i} at {rts[i]:.3f} min", *ms1[i].get_peaks()) for i in picks]
    if args.sum:
        mz = np.concatenate([b[1] for b in blocks])
        it = np.concatenate([b[2] for b in blocks])
        blocks = [(f"sum of scans {picks[0]}-{picks[-1]}", mz, it)]
    for title, mz, it in blocks:
        if args.collapse or args.sum:
            mz, it = collapse_grid(np.asarray(mz, float), np.asarray(it, float))
        sel = (mz >= args.lo) & (mz <= args.hi)
        m, y = mz[sel], it[sel]
        print(f"== {title}: {len(mz)} points, {len(m)} in "
              f"{args.lo}-{args.hi}")
        gaps = np.diff(m) / m[1:] * 1e6 if len(m) > 1 else np.array([])
        for k in range(len(m)):
            g = f"{gaps[k - 1]:8.1f}" if k else "        "
            print(f"  {m[k]:12.5f} {y[k]:12.1f}  gap {g} ppm")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
