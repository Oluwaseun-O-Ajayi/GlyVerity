"""Do candidate ions elute with a parent glycan, and what do their isotope patterns say?

For each parent:candidate pair of neutral masses, MS1 extracted-ion traces of [M+zH]z+ are
built (the charge with the larger signal near the parent's apex is used), and reported:
  r        Pearson correlation of the two traces within +/- 0.3 min of the parent apex;
           an adduct or cluster of the parent has the same elution profile (r near 1)
  dRT      apex of candidate minus apex of parent (min)
  ratio    candidate / parent summed intensity in that window
  A1, A2   summed M+1 and M+2 isotope intensity over M+0 (13C spacing 1.00336 / z);
           K adds about 0.07 to A2 and Cl about 0.32, so compare candidate with parent
Usage:
  python scripts/coelution.py run.mzML --rt 16.45 --pairs 1773.7211:1811.6738 1773.7211:1857.6740
"""
from __future__ import annotations

import argparse

import numpy as np

PROTON = 1.007276466812
C13 = 1.0033548378


def trace(spectra, mz: float, ppm: float) -> np.ndarray:
    tol = mz * ppm * 1e-6
    out = []
    for _, m, it in spectra:
        lo, hi = np.searchsorted(m, mz - tol), np.searchsorted(m, mz + tol, side="right")
        out.append(float(it[lo:hi].sum()))
    return np.asarray(out)


def best_charge(spectra, times, mass: float, ppm: float, win) -> tuple[int, np.ndarray]:
    best = (1, np.zeros(len(times)))
    for z in (1, 2, 3):
        tr = trace(spectra, (mass + z * PROTON) / z, ppm)
        if tr[win].sum() > best[1][win].sum():
            best = (z, tr)
    return best


def isotope_ratios(spectra, mass: float, z: int, ppm: float, win) -> tuple[float, float]:
    a = [trace(spectra, (mass + z * PROTON + k * C13) / z, ppm)[win].sum() for k in range(3)]
    return (a[1] / a[0], a[2] / a[0]) if a[0] > 0 else (np.nan, np.nan)


def analyse(spectra, rt: float, pairs, ppm: float = 10.0, half: float = 0.3) -> list[dict]:
    times = np.array([t for t, _, _ in spectra])
    near = np.abs(times - rt) <= 1.0
    out = []
    for parent, cand in pairs:
        zp, tp = best_charge(spectra, times, parent, ppm, near)
        apex = times[near][np.argmax(tp[near])] if tp[near].any() else rt
        win = np.abs(times - apex) <= half
        zc, tc = best_charge(spectra, times, cand, ppm, win)
        r = float(np.corrcoef(tp[win], tc[win])[0, 1]) if tc[win].std() > 0 else np.nan
        apex_c = times[win][np.argmax(tc[win])] if tc[win].any() else np.nan
        out.append({"parent": parent, "cand": cand, "zp": zp, "zc": zc, "r": r,
                    "drt": apex_c - apex, "ratio": tc[win].sum() / max(tp[win].sum(), 1e-12),
                    "iso_p": isotope_ratios(spectra, parent, zp, ppm, win),
                    "iso_c": isotope_ratios(spectra, cand, zc, ppm, win)})
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mzml")
    ap.add_argument("--rt", type=float, required=True, help="parent retention time (min)")
    ap.add_argument("--pairs", nargs="+", required=True, help="parent:candidate neutral masses")
    ap.add_argument("--ppm", type=float, default=10.0)
    args = ap.parse_args()
    from glyverity.features import load_mzml_ms1

    exp = load_mzml_ms1(args.mzml, args.rt - 1.5, args.rt + 1.5)
    spectra = []
    for s in exp.getSpectra():
        m, it = s.get_peaks()
        o = np.argsort(m)
        spectra.append((s.getRT() / 60.0, np.asarray(m)[o], np.asarray(it)[o]))
    pairs = [tuple(float(x) for x in p.split(":")) for p in args.pairs]
    print(f"{len(spectra)} MS1 scans within {args.rt - 1.5:.2f}-{args.rt + 1.5:.2f} min")
    print("   parent  z   candidate  z  delta_Da      r   dRT_min    ratio   A1,A2 parent   A1,A2 cand")
    for d in analyse(spectra, args.rt, pairs, args.ppm):
        print(f"{d['parent']:9.4f} {d['zp']}  {d['cand']:9.4f}  {d['zc']}  {d['cand'] - d['parent']:+8.4f}"
              f"  {d['r']:5.2f}  {d['drt']:+6.3f}  {d['ratio']:7.3f}   "
              f"{d['iso_p'][0]:.2f},{d['iso_p'][1]:.2f}      {d['iso_c'][0]:.2f},{d['iso_c'][1]:.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
