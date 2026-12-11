"""Global m/z error from target vs decoy matches over a wide window."""

import numpy as np

from glyverity.fdr import decoy_libraries, estimate_mass_offset, odd_h_shifts


def _setup(rng, offset_ppm, n_real=60, n_noise=600):
    targets = np.sort(rng.uniform(1000, 4000, 1500))
    real = rng.choice(targets, n_real, replace=False) * (1 + (offset_ppm + rng.normal(0, 2, n_real)) * 1e-6)
    noise = rng.uniform(1000, 4000, n_noise)
    decoys, _ = decoy_libraries(targets, odd_h_shifts(), ppm=10)
    return np.concatenate([real, noise]), targets, decoys


def test_finds_a_large_offset():
    rng = np.random.default_rng(3)
    q, t, d = _setup(rng, 140.0)
    r = estimate_mass_offset(q, t, d, window_ppm=200)
    assert r["accepted"] and abs(r["offset_ppm"] - 140.0) < 2


def test_finds_a_negative_offset():
    rng = np.random.default_rng(4)
    q, t, d = _setup(rng, -85.0)
    r = estimate_mass_offset(q, t, d, window_ppm=200)
    assert r["accepted"] and abs(r["offset_ppm"] + 85.0) < 2


def test_noise_only_is_not_accepted():
    rng = np.random.default_rng(5)
    q, t, d = _setup(rng, 0.0, n_real=0, n_noise=800)
    r = estimate_mass_offset(q, t, d, window_ppm=200)
    assert not r["accepted"] and r["offset_ppm"] == 0.0


def test_false_acceptance_is_rare():
    acc = 0
    for s in range(60):
        rng = np.random.default_rng(1000 + s)
        q, t, d = _setup(rng, 0.0, n_real=0, n_noise=800)
        acc += estimate_mass_offset(q, t, d, window_ppm=200)["accepted"]
    assert acc <= 3  # observed 5 of 300 over seeds 100-399 when this test was written
