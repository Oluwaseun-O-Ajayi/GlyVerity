import numpy as np

from glyverity.fdr import best_errors, decoy_libraries, grouped_qvalues, odd_h_shifts, qvalues


def _base_q(sm, t, ppm=10):
    libs, _ = decoy_libraries(t, odd_h_shifts(), ppm=ppm)
    sc = [len(t) / len(lib) for lib in libs]
    return qvalues(best_errors(sm, t), [best_errors(sm, lib) for lib in libs], max_ppm=ppm,
                   scale=sc)


def test_base_group_unchanged_by_expansion():
    rng = np.random.default_rng(3)
    t0 = np.sort(rng.uniform(1200, 3200, 400))
    t1 = np.sort(rng.uniform(1200, 3200, 1200))  # large expansion
    sm = np.concatenate([t0[:50] * (1 + 2e-6), rng.uniform(1200, 3200, 300)])
    q, g = grouped_qvalues(sm, [t0, t1], odd_h_shifts(), 10)
    qb = _base_q(sm, t0)
    base = g == 0
    assert base.sum() >= 50
    assert np.allclose(q[base], qb[base], equal_nan=True)


def test_expansion_hits_get_their_own_q():
    rng = np.random.default_rng(4)
    t0 = np.sort(rng.uniform(1200, 3200, 400))
    t1 = np.sort(rng.uniform(1200, 3200, 400))
    sm = np.concatenate([t0[:40], t1[:10] * (1 + 1e-6)])
    q, g = grouped_qvalues(sm, [t0, t1], odd_h_shifts(), 10)
    assert np.sum(g == 1) >= 10
    assert np.nanmax(q[g == 1]) <= 0.05
