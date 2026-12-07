"""Per-minute profile of a detector trace exported by tools/thermo_channels (CSV: time_min, channels).

Prints, for each bin, the trace maximum above the run baseline (the 5th percentile), with a bar on a
log scale (one # per 0.1 decade above 1), so glycan peaks stay visible beside a large injection front. Used to set a census
retention-time window from the FLD before any MS processing.

Usage: python scripts/trace_summary.py trace.csv [more.csv | folder ...] [--column Emission_1] [--bin 1.0]
(a folder stands for every *_UV1.csv file in it)
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from glyverity.io_traces import read_trace_csv


def summarize(path: str, column: str, bin_min: float) -> None:
    tr = read_trace_csv(Path(path), column)
    t, y = np.asarray(tr.times, float), np.asarray(tr.values, float)
    base = float(np.percentile(y, 5))
    edges = np.arange(np.floor(t.min()), t.max() + bin_min, bin_min)
    idx = np.digitize(t, edges) - 1
    peak = np.array([(y[idx == i].max() - base) if np.any(idx == i) else 0.0 for i in range(len(edges) - 1)])
    print(f"== {path}")
    print(f"{len(t)} points, {t.min():.2f} to {t.max():.2f} min; baseline (5th percentile) {base:.4g}")
    print(f"maximum above baseline per {bin_min:g} min:")
    for i in range(len(edges) - 1):
        bar = int(round(10 * np.log10(peak[i]))) if peak[i] > 1 else 0
        print(f"  {edges[i]:6.1f}  {peak[i]:10.4g}  {'#' * bar}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("csv", nargs="+")
    ap.add_argument("--column", default="Emission_1")
    ap.add_argument("--bin", type=float, default=1.0, help="bin width in minutes")
    args = ap.parse_args()
    paths = []
    for p in args.csv:
        paths += sorted(str(x) for x in Path(p).glob("*_UV1.csv")) if Path(p).is_dir() else [p]
    if not paths:
        print("no trace files found")
        return 1
    for p in paths:
        summarize(p, args.column, args.bin)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
