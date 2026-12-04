"""List near-miss species (target error 10-50 ppm) and look for a shared mass offset.

For each species seen as a protonated ion, the neutral mass is (m/z - proton) * z and the
offset to its nearest target is mass * ppm / (1e6 + ppm). Real species with an unlisted small
mass difference share one offset in daltons; chance matches spread evenly. Usage:
    python scripts/near_miss.py RESULTS/run/census/census_features.tsv [more tables]
"""
from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

PROTON = 1.00727646688


def near_misses(path: Path, lo: float = 10.0, hi: float = 50.0) -> list[tuple]:
    best: dict[str, tuple] = {}
    for row in csv.DictReader(path.open(), delimiter="\t"):
        if row["ion_form"] != "H":
            continue
        try:
            ppm = float(row["species_target_ppm"])
        except ValueError:
            continue
        if not lo < abs(ppm) <= hi:
            continue
        sid, z, inten = row["species"], int(row["charge"]), float(row["intensity"])
        if sid in best and best[sid][3] >= inten:
            continue
        mass = (float(row["mz"]) - PROTON) * z
        best[sid] = (mass, ppm, float(row["rt_min"]), inten, mass * ppm / (1e6 + ppm))
    return sorted(best.values(), key=lambda r: -r[3])


def main(paths: list[str]) -> int:
    for p in paths:
        rows = near_misses(Path(p))
        print(f"\n{'/'.join(Path(p).parts[-4:-2])}: {len(rows)} near-miss species (10-50 ppm)")
        print("   neutral     ppm   rt_min   intensity   offset_mDa")
        for m, ppm, rt, inten, off in rows[:25]:
            print(f"  {m:10.4f} {ppm:+6.1f} {rt:8.3f} {inten:11.0f}  {off * 1000:+8.1f}")
        hist = Counter(round(r[4] * 1000 / 5) * 5 for r in rows)  # 5 mDa bins
        top = ", ".join(f"{k:+d} mDa: {v}" for k, v in hist.most_common(6))
        print(f"  most common offsets (5 mDa bins): {top}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
