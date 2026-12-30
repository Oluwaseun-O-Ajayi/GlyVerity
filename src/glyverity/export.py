"""Outputs for other tools and for the run as a whole.

* :func:`band_status`: whether a run's composition matches are exchangeable with decoy matches
  in the 15-30 and 30-50 ppm bands, so a reader sees beside the q-values whether the decoys
  describe the run's chance matches.
* :func:`glyvas_targets`: the confident labelled glycans of a run as a target table for GlyVAS
  (``lcms-batch --targets``, doi:10.5281/zenodo.21652568), which quantifies each target from
  the mzML and compares the profile with the fluorescence trace of the same injection.
"""

from __future__ import annotations

import csv
from pathlib import Path

from glyverity import chemistry as ch
from glyverity.annotate import composition_string


def band_status(bands: dict[str, tuple[int, float]], alpha: float = 0.01) -> tuple[str, dict]:
    """Status of the decoy model for one run from target and decoy counts in error bands.

    ``bands`` maps a band name to (target count, decoy mean). For each band the Poisson upper
    tail P(X >= target | decoy mean) is computed; the status is "exchangeable" when no band has
    P < ``alpha``, otherwise "target excess in <bands>". The q-values assume exchangeability, so
    a run with an excess has more near-misses than the decoys predict and its q-values should
    be read with that in mind.
    """
    from scipy.stats import poisson

    pvals = {}
    for name, (t, d) in bands.items():
        pvals[name] = float(poisson.sf(t - 1, d)) if (t > 0 and d > 0) else (1.0 if t == 0 else 0.0)
    bad = [n for n, p in pvals.items() if p < alpha]
    return ("exchangeable" if not bad else "target excess in " + ", ".join(bad)), pvals


def glyvas_targets(rows, label: str, path: Path, rt_pad: float = 0.3) -> int:
    """Write ``name, mz, glycan, rt_min, rt_max`` for GlyVAS and return the number of rows.

    ``rows`` holds one item per confident labelled glycan: (composition dict, charges seen as
    protonated ions, earliest member retention time, latest member retention time), in minutes.
    m/z values are theoretical [M+zH]z+ for the label; the retention window is the members'
    span widened by ``rt_pad`` minutes on each side.
    """
    glyvas_label = {"ProA": "procainamide", "RFMS": "RapiFluor-MS"}.get(label, label)
    n = 0
    with Path(path).open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "mz", "glycan", "rt_min", "rt_max", "label"])
        for comp, charges, t0, t1 in rows:
            if comp.get("OAc"):
                continue  # GlyVAS compositions have no O-acetyl term
            name = composition_string(comp)
            m = ch.glycan_neutral_mass(comp, label)
            for z in sorted(set(charges)):
                w.writerow([f"{name}_{z}+", f"{ch.mz(m, z, {'H+': z}):.5f}", name,
                            f"{max(0.0, t0 - rt_pad):.3f}", f"{t1 + rt_pad:.3f}", glyvas_label])
                n += 1
    return n
