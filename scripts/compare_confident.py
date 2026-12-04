"""Compare confident species (q <= 0.05) between two census runs of the same file.

For each protonated feature of a confident species in run A, print what run B made of the
same feature (feature ids match when the input and feature settings are the same). Usage:
    python scripts/compare_confident.py A/census_features.tsv B/census_features.tsv
"""
from __future__ import annotations

import csv
import sys


def load(path: str) -> dict[str, dict]:
    with open(path) as fh:
        return {r["feature_id"]: r for r in csv.DictReader(fh, delimiter="\t")}


def confident(rows: dict[str, dict]) -> dict[str, dict]:
    best: dict[str, dict] = {}
    for r in rows.values():
        if r["ion_form"] != "H" or not r["species_q"] or float(r["species_q"]) > 0.05:
            continue
        if r["species"] not in best or float(r["intensity"]) > float(best[r["species"]]["intensity"]):
            best[r["species"]] = r
    return best


def main(a_path: str, b_path: str) -> int:
    a, b = load(a_path), load(b_path)
    ca, cb = confident(a), confident(b)
    print(f"confident species: A {len(ca)}, B {len(cb)}")
    print("A only (strongest protonated feature; what B did with it):")
    b_species_conf = {r["species"] for r in cb.values()}
    for r in sorted(ca.values(), key=lambda r: -float(r["intensity"])):
        rb = b.get(r["feature_id"])
        if rb and rb["ion_form"] == "H" and rb["species"] in b_species_conf:
            continue  # still a protonated ion of a confident species in B
        mz, z = float(r["mz"]), int(r["charge"])
        state = "missing in B" if rb is None else (
            f"B: form {rb['ion_form']}, class {rb['class']}, ppm {rb['species_target_ppm']}, "
            f"q {rb['species_q'] or '-'}")
        print(f"  {(mz - 1.00727646688) * z:10.4f} {float(r['rt_min']):7.3f} min z={z} "
              f"{float(r['intensity']):11.0f} ppm {r['species_target_ppm']:>6} q {r['species_q']}"
              f"  {r['matches'][:40]:<40} | {state}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(*sys.argv[1:3]))
