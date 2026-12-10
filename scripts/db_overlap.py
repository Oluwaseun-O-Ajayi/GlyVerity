"""Compare confident census species with a lab's own glycan composition list.

Reads the list as converted to data/catalog/pxd078897_rfms_glycan_db.tsv (sheet, name,
composition, charge, precursor_mz) and one or more census_features.tsv tables. For each table it
prints the confident species (q <= 0.05) whose best composition is in or not in the list, and the
list compositions inside the census search space that the census did not call confident.

Usage: python scripts/db_overlap.py DB.tsv SHEET census_features.tsv [more ...] [--q 0.05]
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from census_run import SEARCH  # noqa: E402

_RES = re.compile(r"(Hex|HexNAc|dHex|NeuAc|NeuGc)(\d+)")


def parse(comp: str) -> dict[str, int]:
    return {k: int(v) for k, v in _RES.findall(comp)}


def in_space(comp: dict[str, int]) -> bool:
    keys = set(comp) | set(SEARCH)
    return all(k in SEARCH and SEARCH[k][0] <= comp.get(k, 0) <= SEARCH[k][1] for k in keys)


_MATCH = re.compile(r"([A-Za-z0-9]+)\(([^)]*)\)(\[[^\]]*\])?")


def best_reading(matches: str, label: str = "RFMS") -> str:
    """The composition a species is read as: the first unflagged match with the label's end
    group, else the first unflagged match, else the first match."""
    found = _MATCH.findall(matches)
    if not found:
        return ""
    for name, end, flags in found:
        if end == label and not flags:
            return name
    for name, _, flags in found:
        if not flags:
            return name
    return found[0][0]


def confident_species(path: Path, qmax: float) -> dict[str, tuple[str, float, float]]:
    """species id -> (best composition, summed protonated intensity, q)."""
    out: dict[str, list] = {}
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r["species_q"] or float(r["species_q"]) > qmax:
                continue
            comp = best_reading(r["matches"])
            s = out.setdefault(r["species"], [comp, 0.0, float(r["species_q"])])
            if r["ion_form"] == "H":
                s[1] += float(r["intensity"])
    return {k: tuple(v) for k, v in out.items()}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("db", type=Path)
    ap.add_argument("sheet")
    ap.add_argument("tables", nargs="+", type=Path)
    ap.add_argument("--q", type=float, default=0.05)
    args = ap.parse_args()
    with args.db.open() as fh:
        lib = {r["composition"] for r in csv.DictReader(fh, delimiter="\t") if r["sheet"] == args.sheet}
    if not lib:
        print(f"no compositions for sheet '{args.sheet}'")
        return 1
    inside = {c for c in lib if in_space(parse(c))}
    print(f"list '{args.sheet}': {len(lib)} compositions, {len(inside)} inside the census search space {SEARCH}")
    for t in args.tables:
        sp = confident_species(t, args.q)
        comps: dict[str, float] = {}
        for comp, inten, _ in sp.values():
            comps[comp] = comps.get(comp, 0.0) + inten
        total = sum(comps.values()) or 1.0
        hit = {c: v for c, v in comps.items() if c in lib}
        miss = {c: v for c, v in comps.items() if c not in lib}
        print(f"\n== {t}")
        print(f"confident species {len(sp)}, compositions {len(comps)}: in list {len(hit)} "
              f"({sum(hit.values()) / total:.1%} of protonated intensity), not in list {len(miss)} "
              f"({sum(miss.values()) / total:.1%})")
        for c, v in sorted(miss.items(), key=lambda x: -x[1]):
            print(f"  not in list: {c:<28} {v / total:7.2%}")
        unseen = sorted(inside - set(comps))
        print(f"list compositions inside the search space not called confident: {len(unseen)}")
        for c in unseen:
            print(f"  {c}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
