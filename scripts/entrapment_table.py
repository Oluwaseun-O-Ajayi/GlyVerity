"""Collect the entrapment rows of census_run.tsv files into one table.

Usage: python scripts/entrapment_table.py RESULTS_DIR [RESULTS_DIR ...] > entrapment.tsv
Each RESULTS_DIR is searched recursively for census_run.tsv.
"""
import csv
import sys
from pathlib import Path

KEYS = ["run_status", "confident_q005", "entrapment_r_eff", "entrapment_r_size",
        "entrapment_q0.01_n_target", "entrapment_q0.01_n_entrapment",
        "entrapment_q0.01_fdp_combined", "entrapment_q0.01_fdp_lower",
        "entrapment_q0.05_n_target", "entrapment_q0.05_n_entrapment",
        "entrapment_q0.05_fdp_combined", "entrapment_q0.05_fdp_lower"]


def main(dirs: list[str]) -> int:
    w = csv.writer(sys.stdout, delimiter="\t")
    w.writerow(["path", "label", *KEYS])
    n = 0
    for d in dirs:
        for p in sorted(Path(d).expanduser().rglob("census_run.tsv")):
            with p.open() as fh:
                kv = dict(r for r in csv.reader(fh, delimiter="\t") if len(r) == 2)
            if "entrapment_r_eff" not in kv:
                continue
            w.writerow([str(p.parent.parent.relative_to(Path(d).expanduser().parent)),
                        kv.get("label", ""), *[kv.get(k, "") for k in KEYS]])
            n += 1
    print(f"{n} runs", file=sys.stderr)
    return 0 if n else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
