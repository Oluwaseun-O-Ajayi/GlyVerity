"""Mass error and peak width from a labelled dextran ladder run (an independent m/z calibrant).

For each glucose oligomer Hex(n) with the given label, at charges 1-3, the script finds the MS1
scans where that ion is strongest, sums their profile (identical m/z values added, as for
stacked-slice files), and measures the peak in a window of +/- WIN ppm around the expected m/z:
apex, intensity-weighted centroid of the points above half maximum, full width at half maximum,
and the signed error of the centroid. A straight line error = a + b * (m/z / 1000) is fitted to the
ions with enough signal, weighted by intensity.

Usage: python scripts/dextran_cal.py run.mzML --label ProA [--nmax 20] [--win 150] [--scans 5]
"""

from __future__ import annotations

import argparse

import numpy as np

from glyverity import chemistry as ch
from glyverity.features import collapse_grid


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mzml")
    ap.add_argument("--label", required=True, choices=["2-AB", "ProA", "RFMS"])
    ap.add_argument("--nmin", type=int, default=2)
    ap.add_argument("--nmax", type=int, default=20)
    ap.add_argument("--win", type=float, default=150.0, help="half window around the expected m/z (ppm)")
    ap.add_argument("--scans", type=int, default=5, help="scans summed around the strongest one")
    ap.add_argument("--min-intensity", type=float, default=2e4, help="summed apex needed for the fit")
    args = ap.parse_args()
    import pyopenms as oms

    exp = oms.MSExperiment()
    oms.MzMLFile().load(args.mzml, exp)
    scans = [s for s in exp if s.getMSLevel() == 1]
    rts = np.array([s.getRT() / 60.0 for s in scans])
    peaks = []
    for s in scans:
        mz, it = s.get_peaks()
        peaks.append(collapse_grid(np.asarray(mz, float), np.asarray(it, float)))
    rows = []
    print(f"== {args.mzml}")
    print("ion             expected_mz   rt_min   apex_mz   centroid_mz  error_ppm  fwhm_ppm  summed_apex")
    for n in range(args.nmin, args.nmax + 1):
        m = ch.glycan_neutral_mass({"Hex": n}, args.label)
        for z in (1, 2, 3):
            t = ch.mz(m, z, {"H+": z})
            lo, hi = t * (1 - args.win * 1e-6), t * (1 + args.win * 1e-6)
            inten = np.array([y[(x >= lo) & (x <= hi)].sum() for x, y in peaks])
            if inten.max() <= 0:
                continue
            k = int(np.argmax(inten))
            sel = range(max(0, k - args.scans // 2), min(len(peaks), k + args.scans // 2 + 1))
            x = np.concatenate([peaks[i][0] for i in sel])
            y = np.concatenate([peaks[i][1] for i in sel])
            x, y = collapse_grid(x, y)
            w = (x >= lo) & (x <= hi)
            x, y = x[w], y[w]
            if len(x) < 3:
                continue
            top = y.max()
            half = y >= top / 2
            cen = float((x[half] * y[half]).sum() / y[half].sum())
            fwhm = float((x[half].max() - x[half].min()) / t * 1e6)
            err = (cen - t) / t * 1e6
            rows.append((t, err, top, fwhm))
            print(f"Hex{n:<2d} z={z}      {t:11.4f}  {rts[k]:7.2f}  {x[np.argmax(y)]:10.4f}  {cen:11.4f}  "
                  f"{err:9.1f}  {fwhm:8.1f}  {top:11.0f}")
    use = [r for r in rows if r[2] >= args.min_intensity]
    print(f"\nions with summed apex >= {args.min_intensity:g}: {len(use)} of {len(rows)}")
    if len(use) >= 3:
        t = np.array([r[0] for r in use]) / 1000.0
        e = np.array([r[1] for r in use])
        wt = np.sqrt(np.array([r[2] for r in use]))
        b, a = np.polyfit(t, e, 1, w=wt)
        res = e - (a + b * t)
        print(f"fit: error_ppm = {a:+.2f} {b:+.2f} * (m/z / 1000); residual sd {np.std(res):.2f} ppm; "
              f"median error {np.median(e):+.2f} ppm; median FWHM {np.median([r[3] for r in use]):.1f} ppm")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
