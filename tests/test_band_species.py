import csv
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location("band_species", Path(__file__).parents[1] / "scripts" / "band_species.py")
bs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bs)
P = bs.PROTON

COLS = ["feature_id", "mz", "charge", "rt_min", "intensity", "species", "ion_form", "class",
        "matches", "species_target_ppm", "species_q"]


def _write(tmp_path, rows):
    p = tmp_path / "census_features.tsv"
    with p.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(COLS)
        for r in rows:
            w.writerow(r)
    return p


def test_band_species_partner_and_delta(tmp_path):
    parent = 1773.7211
    rows = [
        # confident parent at 16.40 min, two charge states
        ["f1", f"{(parent + 2 * P) / 2:.4f}", 2, "16.400", "1e8", "s1", "H", "glycan", "G0F", "-0.5", "0.01"],
        ["f2", f"{(parent + P):.4f}", 1, "16.400", "1e6", "s1", "H", "glycan", "G0F", "-0.5", "0.01"],
        # band species co-eluting, +83.9528 Da
        ["f3", f"{(parent + 83.9528 + 2 * P) / 2:.4f}", 2, "16.420", "2e6", "s2", "H", "glycan", "X", "+35.0", "0.5"],
        # band species far away in time
        ["f4", f"{(1500.0 + P):.4f}", 1, "30.000", "1e5", "s3", "H", "glycan", "Y", "-41.0", "0.7"],
        # outside band
        ["f5", f"{(1600.0 + P):.4f}", 1, "16.400", "1e5", "s4", "H", "glycan", "Z", "+12.0", "0.3"],
    ]
    sp = bs.load_species(_write(tmp_path, rows))
    out = bs.band_rows(sp, 30, 50, 0.1, 0.05)
    assert [r["species"] for r in out] == ["s2", "s3"]
    assert abs(out[0]["delta"] - 83.9528) < 2e-3
    assert out[1]["partner"] is None
