import numpy as np

from glyverity.fdr import PENT_RESIDUE, entrapment_check, entrapment_library, odd_h_shifts


def _targets():
    rng = np.random.default_rng(0)
    return np.sort(rng.uniform(1200, 3200, 400))


def test_pentose_mass():
    # C5H8O4 monoisotopic
    assert abs(PENT_RESIDUE - 132.04226) < 1e-4


def test_library_drops_target_coincidences():
    t = np.array([1500.0, 1500.0 + PENT_RESIDUE + 0.001, 2000.0])
    e, n = entrapment_library(t, ppm=10)
    # 1500 + pent lies 0.5 ppm from a target and is dropped
    assert n == 1
    assert np.all(np.abs(e - (1500.0 + PENT_RESIDUE)) > 0.01)


def test_true_target_hits_give_no_entrapment():
    t = _targets()
    e, _ = entrapment_library(t, ppm=10)
    sm = t[:60] * (1 + 1e-6)
    out = entrapment_check(sm, t, e, odd_h_shifts(), ppm=10)
    v = out["alpha"][0.05]
    assert v["n_entrapment"] == 0
    assert v["n_target"] > 0
    assert v["fdp_lower"] == 0


def test_entrapment_hits_are_counted():
    t = _targets()
    e, _ = entrapment_library(t, ppm=10)
    sm = np.concatenate([t[:60], e[:5]])
    out = entrapment_check(sm, t, e, odd_h_shifts(), ppm=10)
    v = out["alpha"][0.05]
    assert v["n_entrapment"] == 5
    assert out["r_eff"] > 0
    assert abs(v["fdp_lower"] - 5 / (v["n_target"] + 5)) < 1e-12
    assert v["fdp_combined"] >= v["fdp_lower"]
