"""Tests for glyverity.discover on simulated species lists."""

import numpy as np

from glyverity.discover import discover_offsets


def _background(rng, n=400):
    mass = rng.uniform(1200, 3500, n)
    rt = rng.uniform(10, 40, n)
    inten = 10 ** rng.uniform(4, 7, n)
    return mass, rt, inten


def test_finds_planted_offset_and_nothing_else():
    rng = np.random.default_rng(0)
    mass, rt, inten = _background(rng)
    parents = rng.choice(len(mass), 8, replace=False)
    m2 = mass[parents] + 83.9529 + rng.normal(0, 0.001, 8)
    rt2 = rt[parents] + rng.normal(0, 0.005, 8)
    i2 = inten[parents] * 0.01
    found, info = discover_offsets(np.r_[mass, m2], np.r_[rt, rt2], np.r_[inten, i2], known=[])
    assert info["threshold"] is not None
    assert len(found) == 1
    assert abs(found[0].delta - 83.9529) < 0.003 and found[0].n_parents == 8
    assert abs(info["top"][0][0] - 83.9529) < 0.003 and info["top"][0][1] == 8


def test_no_offset_without_planted_relation():
    for seed in range(5):
        rng = np.random.default_rng(seed + 10)
        mass, rt, inten = _background(rng)
        found, _ = discover_offsets(mass, rt, inten, known=[])
        assert found == []


def test_known_offsets_are_excluded():
    rng = np.random.default_rng(1)
    mass, rt, inten = _background(rng)
    parents = rng.choice(len(mass), 8, replace=False)
    m2 = mass[parents] + 37.9559
    found, _ = discover_offsets(np.r_[mass, m2], np.r_[rt, rt[parents]],
                                np.r_[inten, inten[parents] * 0.01], known=[37.9559])
    assert found == []


def test_ladder_of_non_glycan_parents_is_not_learned():
    rng = np.random.default_rng(2)
    mass, rt, inten = _background(rng)
    glycan = np.ones(mass.size, bool)
    # a polymer ladder: 12 ions 44.0262 Da apart at each of 8 retention times, strongest first
    lad_m, lad_t, lad_w = [], [], []
    for t in rng.uniform(10, 40, 8):
        for k in range(12):
            lad_m.append(700.0 + 44.0262 * k)
            lad_t.append(t)
            lad_w.append(1e6 * 0.8 ** k)
    m = np.r_[mass, lad_m]
    t = np.r_[rt, lad_t]
    w = np.r_[inten, lad_w]
    ok = np.r_[glycan, np.zeros(len(lad_m), bool)]
    found_all, _ = discover_offsets(m, t, w, known=[])
    assert any(abs(o.delta - 44.0262) < 0.003 for o in found_all)
    found_glycan, _ = discover_offsets(m, t, w, known=[], parent_ok=ok)
    assert found_glycan == []
