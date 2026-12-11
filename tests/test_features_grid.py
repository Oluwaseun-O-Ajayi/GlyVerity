"""Stacked ion-mobility slices on a shared m/z grid are collapsed and centroided on load."""

import numpy as np
import pytest

from glyverity.features import collapse_grid, duplicate_share, load_mzml_ms1

oms = pytest.importorskip("pyopenms")


def _grid_spectrum(rng, centre=1222.0, slices=20, step_ppm=11.2):
    grid = centre * (1 + step_ppm * 1e-6) ** np.arange(-12, 13)
    prof = 1e4 * np.exp(-0.5 * ((grid - centre) / (centre * 18e-6)) ** 2)
    mz, it = [], []
    for _ in range(slices):  # each slice: the same grid, a share of the signal, some zeros
        w = rng.uniform(0.5, 1.5, len(grid)) / slices
        w[rng.random(len(grid)) < 0.3] = 0.0
        mz.append(grid)
        it.append(prof * w)
    return np.concatenate(mz), np.concatenate(it)


def test_duplicate_share_and_collapse():
    rng = np.random.default_rng(1)
    mz, it = _grid_spectrum(rng)
    assert duplicate_share(mz) > 0.8
    assert duplicate_share(np.array([100.0, 100.5, 101.0])) == 0.0
    u, y = collapse_grid(mz, it)
    assert len(u) <= 25 and np.all(np.diff(u) > 0)
    assert y.sum() == pytest.approx(it.sum())


def _write(path, spectra, declared):
    exp = oms.MSExperiment()
    for i, (mz, it) in enumerate(spectra):
        s = oms.MSSpectrum()
        s.setMSLevel(1)
        s.setRT(60.0 * (20 + i * 0.03))
        o = np.argsort(mz, kind="stable")
        s.set_peaks((mz[o], it[o]))
        s.setType(declared)
        exp.addSpectrum(s)
    oms.MzMLFile().store(str(path), exp)


def test_grid_spectra_are_centroided(tmp_path):
    rng = np.random.default_rng(2)
    p = tmp_path / "grid.mzML"
    _write(p, [_grid_spectrum(rng) for _ in range(5)], oms.SpectrumSettings.SpectrumType.CENTROID)
    rep = {}
    exp = load_mzml_ms1(str(p), 19, 21, report=rep)
    assert rep["grid_collapsed"] and rep["duplicate_share"] > 0.8
    errs = []
    for s in exp:
        mz, it = s.get_peaks()
        errs.append((mz[np.argmax(it)] - 1222.0) / 1222.0 * 1e6)
        assert np.sum(it > 0.2 * it.max()) == 1  # one main centroid per scan
    # per scan within the 10 ppm trace tolerance; the feature m/z averages over scans
    assert max(abs(e) for e in errs) < 10 and abs(np.mean(errs)) < 3
    raw = load_mzml_ms1(str(p), 19, 21, grid_mode="off")
    assert raw.getSpectra()[0].size() > 100


def test_true_centroids_are_left_alone(tmp_path):
    p = tmp_path / "cent.mzML"
    spec = (np.array([500.0, 750.25, 1222.0]), np.array([1e3, 2e3, 3e3]))
    _write(p, [spec] * 3, oms.SpectrumSettings.SpectrumType.CENTROID)
    rep = {}
    exp = load_mzml_ms1(str(p), 19, 21, report=rep)
    assert not rep["grid_collapsed"]
    assert list(exp.getSpectra()[0].get_peaks()[0]) == [500.0, 750.25, 1222.0]


def test_merge_close():
    from glyverity.features import merge_close
    m, y = merge_close(np.array([1222.0, 1222.012, 1222.5]), np.array([1.0, 3.0, 2.0]), 20)
    assert len(m) == 2 and m[0] == pytest.approx(1222.009) and y[0] == 4.0 and m[1] == 1222.5
