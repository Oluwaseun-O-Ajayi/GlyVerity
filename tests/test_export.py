"""Run status from the error bands, and the GlyVAS target table."""

import csv

import pytest

from glyverity.export import band_status, glyvas_targets


def test_band_status():
    s, p = band_status({"15-30 ppm": (6, 5.8), "30-50 ppm": (2, 1.9)})
    assert s == "exchangeable" and p["15-30 ppm"] > 0.3
    s, p = band_status({"15-30 ppm": (25, 13.0), "30-50 ppm": (12, 6.3)})
    assert s == "target excess in 15-30 ppm"  # P 0.0020 and 0.028 (MS113, DEVLOG)
    assert p["15-30 ppm"] == pytest.approx(0.00199, abs=1e-5)
    assert band_status({"x": (0, 0.0)})[0] == "exchangeable"


def test_glyvas_targets(tmp_path):
    out = tmp_path / "t.csv"
    n = glyvas_targets([({"Hex": 5, "HexNAc": 4, "NeuAc": 2}, [2, 3, 2], 29.9, 30.6)], "ProA", out)
    rows = list(csv.DictReader(out.open()))
    assert n == 2 and [r["name"] for r in rows] == ["Hex5HexNAc4NeuAc2_2+", "Hex5HexNAc4NeuAc2_3+"]
    # GlyVAS glycan_mz('Hex5HexNAc4NeuAc2', 2, 'procainamide') gives 1221.985552744337
    assert float(rows[0]["mz"]) == pytest.approx(1221.98555, abs=1e-5)
    assert rows[0]["rt_min"] == "29.600" and rows[0]["rt_max"] == "30.900"
    assert rows[0]["label"] == "procainamide"
