"""Count species by absolute target error (5-ppm bins) in census_features.tsv files.

Chance matches are spread evenly over ppm, so their count per bin is flat; the 30-50 ppm bins
give that chance level. A tail of true matches with large mass errors would instead raise the
15-30 ppm bins above it and fall off with error. Usage:
    python scripts/band_profile.py RESULTS/*/census/census_features.tsv
"""
from __future__ import annotations

import csv
import sys
from itertools import pairwise
from pathlib import Path

import numpy as np

EDGES = [0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50]


def profile(path: Path) -> tuple[list[int], list[float]]:
    err, inten = {}, {}
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sid = row["species"]
            try:
                e = abs(float(row["species_target_ppm"]))
            except ValueError:
                continue
            err[sid] = e
            inten[sid] = inten.get(sid, 0.0) + float(row["intensity"])
    e = np.array(list(err.values()))
    i = np.array([inten[s] for s in err])
    counts, med = [], []
    for lo, hi in pairwise(EDGES):
        m = (e > lo) & (e <= hi) if lo else (e <= hi)
        counts.append(int(m.sum()))
        med.append(float(np.median(i[m])) if m.any() else float("nan"))
    return counts, med


def main(paths: list[str]) -> int:
    bins = [f"{lo}-{hi}" for lo, hi in pairwise(EDGES)]
    total = np.zeros(len(bins), int)
    print("run".ljust(46) + "".join(b.rjust(7) for b in bins) + "   (species per |ppm| bin)")
    for p in paths:
        c, med = profile(Path(p))
        total += c
        name = "/".join(Path(p).parts[-4:-2])
        print(name[:46].ljust(46) + "".join(f"{x:7d}" for x in c))
        print("  median species intensity".ljust(46) + "".join(f"{x:7.0e}" for x in med))
    print("pooled".ljust(46) + "".join(f"{x:7d}" for x in total))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
