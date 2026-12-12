"""Command-line census of one run (kept for the cluster scripts; same as the `glyverity` command).

Usage: python scripts/census_run.py RUN OUTDIR [options]   (see `glyverity --help`)
"""

from glyverity.cli import SEARCH, main  # noqa: F401  (SEARCH is imported by db_overlap.py)

if __name__ == "__main__":
    raise SystemExit(main())
