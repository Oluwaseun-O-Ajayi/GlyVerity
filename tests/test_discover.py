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
    # the ladder step is the strongest candidate when any species may be a parent (its rungs
    # are ions of ions, so the composite rule then also keeps it from being learned)
    _, info_all = discover_offsets(m, t, w, known=[])
    assert abs(info_all["top"][0][0] - 44.0262) < 0.003
    found_glycan, _ = discover_offsets(m, t, w, known=[], parent_ok=ok)
    assert found_glycan == []


def test_composite_offset_on_ion_parents_is_not_learned():
    """An ion of an ion (parents are themselves ions at another learned offset) is dropped,
    the direct offsets from the glycans are kept."""
    rng = np.random.default_rng(3)
    mass, rt, inten = _background(rng)
    parents = rng.choice(len(mass), 8, replace=False)
    a = 100.9427  # first ion form, 10% of the glycan
    b = 125.0758  # second ion form, formed on the first ion (sum 226.0185), 1% of the glycan
    m2 = np.r_[mass[parents] + a, mass[parents] + a + b]
    t2 = np.r_[rt[parents], rt[parents]]
    w2 = np.r_[inten[parents] * 0.1, inten[parents] * 0.01]
    found, _ = discover_offsets(np.r_[mass, m2], np.r_[rt, t2], np.r_[inten, w2], known=[])
    deltas = sorted(round(o.delta, 2) for o in found)
    assert 100.94 in deltas and 226.02 in deltas
    assert 125.08 not in deltas


def test_residue_swap_is_a_known_offset():
    from glyverity.census import known_offsets
    kn = np.array(known_offsets())
    # HexNAc-dHex, Hex-dHex, HexNAc-Hex, NeuAc-Hex, and HexNAc+dHex-Hex (two-step change)
    for d in (57.0215, -57.0215, 15.9949, 41.0265, 129.0426, 187.0845, -187.0845):
        assert np.min(np.abs(kn - d)) < 1e-3


def test_real_ion_forms_are_not_residue_changes():
    """Offsets learned as ion forms in the IgG runs stay out of the residue-change list."""
    from glyverity.census import known_offsets
    kn = np.array(known_offsets())
    for d in (45.0579, 73.0891, 126.0926, 236.0464, 190.0391, 100.9427, 144.9795, 234.0496):
        assert np.min(np.abs(kn - d)) > 0.005
