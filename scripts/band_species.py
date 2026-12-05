"""List the species whose best target error falls in a ppm band, with their co-eluting partner.

The 30-50 ppm band is used to check that composition decoys match chance at the right rate.
For each species in the band this prints its neutral mass, signed error, retention time,
summed intensity, ion forms, class and matches, then the strongest confident species
(q <= --q) eluting within --rt min, with the mass difference to it. A difference that recurs
across species points to an unexplained ion form; no partner points to an independent
compound. Usage:
    python scripts/band_species.py RUN/census/census_features.tsv [--lo 30 --hi 50]
        [--rt 0.1] [--q 0.05] [--top 40]
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

PROTON = 1.00727646688


def load_species(path: Path) -> dict[str, dict]:
    """One record per species: neutral mass from its strongest protonated feature."""
    sp: dict[str, dict] = {}
    for row in csv.DictReader(path.open(), delimiter="\t"):
        sid = row["species"]
        rec = sp.setdefault(sid, {"species": sid, "intensity": 0.0, "forms": set(), "mass": None,
                                  "h_int": -1.0, "rt": None, "class": row["class"],
                                  "matches": row["matches"], "ppm": row["species_target_ppm"],
                                  "q": row["species_q"]})
        inten = float(row["intensity"])
        rec["intensity"] += inten
        rec["forms"].add(row["ion_form"])
        if row["ion_form"] == "H" and inten > rec["h_int"]:
            rec["h_int"] = inten
            rec["mass"] = (float(row["mz"]) - PROTON) * int(row["charge"])
            rec["rt"] = float(row["rt_min"])
    out = {}
    for sid, r in sp.items():
        try:
            r["ppm"] = float(r["ppm"])
        except ValueError:
            continue
        r["q"] = float(r["q"]) if r["q"] not in ("", "nan") else float("nan")
        if r["mass"] is not None:
            out[sid] = r
    return out


def band_rows(sp: dict[str, dict], lo: float, hi: float, rt_tol: float, qmax: float) -> list[dict]:
    conf = [r for r in sp.values() if r["q"] == r["q"] and r["q"] <= qmax]
    rows = []
    for r in sp.values():
        if not lo < abs(r["ppm"]) <= hi:
            continue
        near = [c for c in conf if c is not r and abs(c["rt"] - r["rt"]) <= rt_tol]
        part = max(near, key=lambda c: c["intensity"]) if near else None
        rows.append({**r, "partner": part,
                     "delta": (r["mass"] - part["mass"]) if part else None})
    return sorted(rows, key=lambda r: -r["intensity"])


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("tables", nargs="+", type=Path)
    ap.add_argument("--lo", type=float, default=30.0)
    ap.add_argument("--hi", type=float, default=50.0)
    ap.add_argument("--rt", type=float, default=0.1, help="co-elution window (min)")
    ap.add_argument("--q", type=float, default=0.05, help="q-value for a confident partner")
    ap.add_argument("--top", type=int, default=40)
    args = ap.parse_args(argv)
    for p in args.tables:
        rows = band_rows(load_species(p), args.lo, args.hi, args.rt, args.q)
        n_p = sum(r["partner"] is not None for r in rows)
        print(f"\n{p}: {len(rows)} species at {args.lo:g}-{args.hi:g} ppm; {n_p} co-elute "
              f"(+/-{args.rt:g} min) with a confident species (q <= {args.q:g})")
        print("   neutral      ppm   rt_min   intensity  forms        delta_Da  partner")
        for r in rows[:args.top]:
            d = f"{r['delta']:+10.4f}" if r["delta"] is not None else "         -"
            pt = (f"{r['partner']['mass']:.4f}@{r['partner']['rt']:.2f}" if r["partner"] else "-")
            forms = ",".join(sorted(r["forms"]))[:11]
            print(f"  {r['mass']:10.4f} {r['ppm']:+6.1f} {r['rt']:8.3f} {r['intensity']:11.0f}  "
                  f"{forms:<11} {d}  {pt}  [{r['class']}] {r['matches'][:60]}")
        deltas = Counter(round(r["delta"], 2) for r in rows if r["delta"] is not None)
        rec = ", ".join(f"{k:+.2f} Da x{v}" for k, v in deltas.most_common(8) if v > 1)
        print(f"  recurring deltas (0.01 Da bins, >1): {rec or 'none'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
