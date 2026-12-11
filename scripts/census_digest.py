"""One table of the key numbers from census logs (glyverity_census.<job>.out).

Columns: run name (from the mzML), features, species, confident species and their share of
feature intensity, exchangeability target / decoy mean in the 15-30 and 30-50 ppm bands, learned
offsets, and the FLD validation (TV distance of protonated and of all assigned ions, their
difference with its 95% bootstrap interval, shuffle p, and the sialic-acid slope of protonated ions).

Usage: python scripts/census_digest.py LOG [LOG ...] > digest.tsv
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

FIELDS = ["run", "features", "species", "confident", "conf_int_share", "ex1530_t", "ex1530_d",
          "ex3050_t", "ex3050_d", "learned", "fld_glycans", "fld_peaks", "tv_prot", "tv_all",
          "tv_diff", "tv_lo", "tv_hi", "shuffle_p", "sia_slope_prot", "lag_min", "lag_r"]


def first(pattern: str, text: str, n: int = 1, flags: int = 0):
    m = re.search(pattern, text, flags)
    if not m:
        return [""] * n if n > 1 else ""
    return list(m.groups()) if n > 1 else m.group(1)


def digest(path: Path) -> dict[str, str]:
    t = path.read_text(errors="replace")
    d = {k: "" for k in FIELDS}
    mz = first(r"^args: (\S+)", t, flags=re.MULTILINE)
    d["run"] = Path(mz).stem if mz else path.name
    d["features"], d["species"] = first(r"-> (\d+) features .*?-> (\d+) species", t, 2)
    finals = re.findall(r"species with q <= 0\.05\s+:\s+(\d+) of (\d+),\s+([\d.]+)%", t)
    if finals:
        d["confident"], d["species"], d["conf_int_share"] = finals[-1]
    d["ex1530_t"], d["ex1530_d"] = first(r"best error 15-30 ppm: target (\d+), decoy mean ([\d.]+)", t, 2)
    d["ex3050_t"], d["ex3050_d"] = first(r"best error 30-50 ppm: target (\d+), decoy mean ([\d.]+)", t, 2)
    d["learned"] = ";".join(f"{a}({b})" for a, b in re.findall(r"learned offset ([+-][\d.]+) Da on (\d+) parents", t))
    d["fld_glycans"], d["fld_peaks"] = first(r"FLD validation: (\d+) confident .*? in (\d+) FLD peaks", t, 2)
    d["tv_prot"], d["sia_slope_prot"] = first(r"^\s+protonated ions\s+([\d.]+)\s+([+-]?[\d.]+)", t, 2, re.MULTILINE)
    d["tv_all"] = first(r"^\s+all assigned ions\s+([\d.]+)", t, flags=re.MULTILINE)
    d["tv_diff"], d["tv_lo"], d["tv_hi"] = first(
        r"TV\(protonated\) - TV\(all assigned\) = ([+-][\d.]+) \(95% bootstrap over peaks ([+-][\d.]+) to ([+-][\d.]+)\)", t, 3)
    d["shuffle_p"] = first(r"\(p = ([\d.]+), \d+ shuffles\)", t)
    d["lag_min"], d["lag_r"] = first(r"FLD-to-MS lag estimated: ([+-][\d.]+) min \(Pearson r ([\d.]+)", t, 2)
    return d


def main(argv: list[str]) -> int:
    if not argv:
        print(__doc__)
        return 1
    print("\t".join(FIELDS))
    for p in argv:
        d = digest(Path(p))
        print("\t".join(d[k] for k in FIELDS))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
