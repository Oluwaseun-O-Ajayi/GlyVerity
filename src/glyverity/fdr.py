"""Target-decoy q-values for composition assignment of species neutral masses.

Decoys follow the octet-rule-violation design of Wang et al. (J. Proteome Res. 2018, 17,
2328-2334, doi:10.1021/acs.jproteome.8b00019): each target mass plus or minus an odd number of
hydrogen atoms. These formulas cannot exist as closed-shell molecules, but they keep the mass
defect of real CHNO molecules, so a decoy library samples the same region of the mass axis as
the targets. Decoy masses that fall within the search tolerance of any target are removed.

Decoy counts are scaled by target library size over decoy library size, so removing decoys
does not make the estimate optimistic. FDR is estimated by separate search: for a score cutoff t (ppm error), the mean number of
species whose best decoy match is within t, over the number whose best target match is within
t, across the decoy libraries. q-values are the running minimum of FDR from the largest cutoff
down. Exchangeability (decoys behave like random target matches) is checked in an error band
where true matches are rare: there the target and decoy match counts should be equal.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from glyverity import chemistry as ch

H = ch.ATOMIC_MASS["H"]


def odd_h_shifts(counts: Sequence[int] = (3, 5, 7, 9), both_signs: bool = True) -> list[float]:
    """Decoy mass shifts of odd numbers of hydrogen atoms (Da)."""
    out = [k * H for k in counts]
    if both_signs:
        out += [-k * H for k in counts]
    return out


def decoy_libraries(targets: np.ndarray, shifts: Sequence[float],
                    ppm: float) -> tuple[list[np.ndarray], list[int]]:
    """One sorted decoy library per shift, with decoys within ``ppm`` of any target removed.

    Returns the libraries and the number removed from each.
    """
    t = np.sort(np.asarray(targets, float))
    libs, removed = [], []
    for d in shifts:
        dec = t + d
        err = best_errors(dec, t)
        keep = err > ppm
        libs.append(np.sort(dec[keep]))
        removed.append(int((~keep).sum()))
    return libs, removed


def lattice_decoy_libraries(targets: np.ndarray, nominal: np.ndarray,
                            shifts: Sequence[int] = (3, 5, 7, 9, -3, -5, -7, -9),
                            ppm: float = 10.0) -> tuple[list[np.ndarray], list[int]]:
    """Decoys that keep each target's own mass defect per dalton.

    For a target of exact mass t and nominal mass N, the decoy for shift k is
    t + k * t / N: k nominal daltons away, carrying the same defect per dalton as the target, so
    it sits on the mass-defect line real molecules follow. An odd-hydrogen decoy instead adds
    0.0078 Da of defect per hydrogen and leaves that line. Decoys within ``ppm`` of any target
    are removed, as in decoy_libraries. Returns the libraries and the number removed from each.
    """
    t = np.asarray(targets, float)
    n = np.asarray(nominal, float)
    ts = np.sort(t)
    libs, removed = [], []
    for k in shifts:
        dec = t + k * t / n
        keep = best_errors(dec, ts) > ppm
        libs.append(np.sort(dec[keep]))
        removed.append(int((~keep).sum()))
    return libs, removed


def best_errors(query: np.ndarray, library: np.ndarray) -> np.ndarray:
    """Absolute ppm error from each query mass to the nearest mass in a sorted library."""
    q = np.asarray(query, float)
    lib = np.asarray(library, float)
    if lib.size == 0:
        return np.full(q.shape, np.inf)
    i = np.clip(np.searchsorted(lib, q), 1, lib.size - 1) if lib.size > 1 else np.zeros(q.shape, int)
    lo = lib[np.maximum(i - 1, 0)]
    hi = lib[i]
    d = np.minimum(np.abs(q - lo), np.abs(q - hi))
    return d / q * 1e6


def signed_errors(query: np.ndarray, library: np.ndarray) -> np.ndarray:
    """Signed ppm error (query minus nearest library mass) for each query mass."""
    q = np.asarray(query, float)
    lib = np.asarray(library, float)
    i = np.clip(np.searchsorted(lib, q), 1, lib.size - 1)
    lo, hi = lib[i - 1], lib[i]
    near = np.where(np.abs(q - lo) <= np.abs(q - hi), lo, hi)
    return (q - near) / near * 1e6


def _theil_sen(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Median of pairwise slopes (pairs closer than 0.05 in x skipped), then median intercept."""
    i, j = np.triu_indices(len(x), 1)
    dx = x[j] - x[i]
    ok = np.abs(dx) > 0.05
    slope = float(np.median((y[j] - y[i])[ok] / dx[ok])) if ok.any() else 0.0
    return slope, float(np.median(y - slope * x))


def _loo_error(x: np.ndarray, y: np.ndarray, with_slope: bool) -> float:
    """Mean absolute leave-one-out residual of the offset-only or the linear model."""
    res = []
    for k in range(len(x)):
        keep = np.arange(len(x)) != k
        if with_slope:
            s, c = _theil_sen(x[keep], y[keep])
        else:
            s, c = 0.0, float(np.median(y[keep]))
        res.append(y[k] - (c + s * x[k]))
    return float(np.mean(np.abs(res)))


def recalibrate(masses: np.ndarray, errors: np.ndarray, anchors: np.ndarray,
                min_anchors: int = 5,
                min_span_kda: float = 1.0) -> tuple[np.ndarray, float, float, int]:
    """Remove a systematic mass error, offset or linear in mass, fitted on anchor species.

    With fewer than ``min_anchors`` anchors nothing is corrected: one or two anchors would set
    the correction from the very species being scored, and that species would then match its
    own correction exactly. Otherwise the median offset is removed, and a Theil-Sen slope
    (median of pairwise slopes) is added only when the anchors span at least ``min_span_kda``
    and the linear model predicts left-out anchors better than the offset alone (mean absolute
    leave-one-out residual). A slope from a few anchors can otherwise shift every species
    outside their range. Returns corrected masses, the slope (ppm per kDa), the intercept at
    2 kDa (ppm) and the anchor count. The same correction is applied to every query mass, so
    targets and decoys are scored alike.
    """
    m = np.asarray(masses, float)
    e = np.asarray(errors, float)
    a = np.asarray(anchors, bool)
    n = int(a.sum())
    if n < min_anchors:
        return m.copy(), 0.0, 0.0, n
    x = m[a] / 1000.0 - 2.0
    y = e[a]
    slope, icpt = 0.0, float(np.median(y))
    if x.max() - x.min() >= min_span_kda and _loo_error(x, y, True) < _loo_error(x, y, False):
        slope, icpt = _theil_sen(x, y)
    corr = icpt + slope * (m / 1000.0 - 2.0)
    return m * (1 - corr * 1e-6), slope, icpt, n


def qvalues(target_err: np.ndarray, decoy_errs: Sequence[np.ndarray],
            max_ppm: float, scale: Sequence[float] | None = None) -> np.ndarray:
    """q-value for each query whose best target error is within ``max_ppm`` (nan otherwise).

    ``scale`` multiplies each library's decoy count, normally target library size over decoy
    library size, so libraries thinned by :func:`decoy_libraries` are not under-counted.
    """
    te = np.asarray(target_err, float)
    q = np.full(te.shape, np.nan)
    hit = te <= max_ppm
    if not hit.any():
        return q
    cut = np.sort(te[hit])
    n_t = np.arange(1, cut.size + 1)
    sc = np.ones(len(decoy_errs)) if scale is None else np.asarray(scale, float)
    n_d = np.mean([k * np.searchsorted(np.sort(d), cut, side="right")
                   for k, d in zip(sc, decoy_errs)], axis=0)
    fdr = np.minimum(n_d / n_t, 1.0)
    qcum = np.minimum.accumulate(fdr[::-1])[::-1]
    idx = np.searchsorted(cut, te[hit], side="right") - 1
    q[hit] = qcum[idx]
    return q


def exchangeability(target_err: np.ndarray, decoy_errs: Sequence[np.ndarray],
                    band: tuple[float, float],
                    scale: Sequence[float] | None = None) -> tuple[int, float, float]:
    """Target and mean decoy match counts with best error inside ``band`` (ppm), and their ratio.

    Only queries with no target match below the band's lower edge are counted, so true matches
    do not enter. A ratio near 1 supports exchangeability; above 1 means decoys under-sample
    random matches and q-values are too optimistic.
    """
    lo, hi = band
    te = np.asarray(target_err, float)
    free = te > lo
    n_t = int(np.sum(free & (te <= hi)))
    sc = np.ones(len(decoy_errs)) if scale is None else np.asarray(scale, float)
    n_d = float(np.mean([k * np.sum(free & (np.asarray(d) > lo) & (np.asarray(d) <= hi))
                         for k, d in zip(sc, decoy_errs)]))
    return n_t, n_d, (n_t / n_d if n_d else np.inf)


FAMILY_STEPS = ("Hex", "HexNAc", "dHex", "NeuAc", "NeuGc")


def systematic_families(masses: np.ndarray, signed_err: np.ndarray, band: tuple[float, float],
                        steps: Sequence[str] = FAMILY_STEPS, step_ppm: float = 5.0,
                        err_ppm: float = 2.0, min_size: int = 3) -> np.ndarray:
    """Mark band matches that belong to a series sharing one mass error.

    A real species family outside the search space (an unlisted end group or modification) is
    read as a run of library entries one residue apart, each off by about the same signed ppm
    error. Chance matches have unrelated errors. Two band matches are linked when their masses
    differ by one residue (within ``step_ppm`` of the larger mass) and their signed errors agree
    within ``err_ppm``; connected groups of at least ``min_size`` are marked. Applied the same
    way to target and decoy errors, so the comparison stays symmetric.
    """
    m = np.asarray(masses, float)
    e = np.asarray(signed_err, float)
    lo, hi = band
    idx = np.flatnonzero((np.abs(e) > lo) & (np.abs(e) <= hi))
    out = np.zeros(m.shape, bool)
    if idx.size < min_size:
        return out
    step_m = np.array([ch.RESIDUE_MASS[s] for s in steps])
    parent = {int(i): int(i) for i in idx}

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a in range(idx.size):
        for b in range(a + 1, idx.size):
            i, j = int(idx[a]), int(idx[b])
            if abs(e[i] - e[j]) > err_ppm:
                continue
            d = abs(m[i] - m[j])
            if np.any(np.abs(d - step_m) <= step_ppm * 1e-6 * max(m[i], m[j])):
                parent[find(i)] = find(j)
    roots = {int(i): find(int(i)) for i in idx}
    sizes: dict[int, int] = {}
    for r in roots.values():
        sizes[r] = sizes.get(r, 0) + 1
    for i, r in roots.items():
        if sizes[r] >= min_size:
            out[i] = True
    return out


def exchangeability_without_families(masses: np.ndarray, target_signed: np.ndarray,
                                     decoy_signed: Sequence[np.ndarray], band: tuple[float, float],
                                     scale: Sequence[float] | None = None,
                                     **family_kw) -> tuple[int, float, float, int, float]:
    """Exchangeability after removing systematic families from targets and decoys alike.

    Returns target count, mean decoy count, ratio, and the numbers of target and (mean) decoy
    band matches removed as family members.
    """
    te = np.abs(np.asarray(target_signed, float))
    t_fam = systematic_families(masses, target_signed, band, **family_kw)
    te_kept = np.where(t_fam, np.inf, te)
    free = te > band[0]  # same query set as exchangeability(): no target match below the band
    des, d_removed = [], []
    for d in decoy_signed:
        d_free = np.where(free, np.asarray(d, float), np.nan)  # same query set as targets
        fam = systematic_families(masses, d_free, band, **family_kw)
        des.append(np.where(fam, np.inf, np.abs(np.asarray(d, float))))
        d_removed.append(int(fam.sum()))
    n_t = int(np.sum(free & (te_kept > band[0]) & (te_kept <= band[1])))
    sc = np.ones(len(des)) if scale is None else np.asarray(scale, float)
    n_d = float(np.mean([k * np.sum(free & (d > band[0]) & (d <= band[1]))
                         for k, d in zip(sc, des)]))
    return (n_t, n_d, (n_t / n_d if n_d else np.inf), int((t_fam & free).sum()),
            float(np.mean(d_removed)) if d_removed else 0.0)


def estimate_mass_offset(masses: np.ndarray, targets: np.ndarray, decoys: Sequence[np.ndarray],
                         window_ppm: float = 200.0, half_width_ppm: float = 5.0,
                         bin_ppm: float = 1.0, p_max: float = 1e-3, min_excess: int = 5) -> dict:
    """Find a global m/z scale error from where target matches outnumber decoy matches.

    Every query mass is matched to its nearest target and, separately, to its nearest mass in
    each decoy library, keeping signed errors within +/- ``window_ppm``. The target count in a
    sliding +/- ``half_width_ppm`` window, minus the mean decoy count in the same window, peaks
    at the run's mass error when real glycans are present; with chance matches only, target and
    decoy counts agree everywhere. The offset is the median target error inside the best
    window. It is accepted when the target count there exceeds the decoy mean (Poisson upper
    tail, multiplied by the number of independent window positions, window/half-width) with
    adjusted p below ``p_max``, by at least ``min_excess`` matches, and by more than the largest
    excess any single decoy library shows over the mean of the other decoy libraries.

    Returns a dict: offset_ppm (0.0 when not accepted), accepted, n_target, decoy_mean, p,
    centre_ppm (the best window's centre).
    """
    from scipy.stats import poisson

    q = np.asarray(masses, float)
    t = np.sort(np.asarray(targets, float))
    te = signed_errors(q, t)
    te = te[np.abs(te) <= window_ppm]
    des = []
    for lib in decoys:
        if len(lib) > 1:
            de = signed_errors(q, np.asarray(lib, float))
            des.append(de[np.abs(de) <= window_ppm])
    centres = np.arange(-window_ppm + half_width_ppm, window_ppm - half_width_ppm + bin_ppm / 2, bin_ppm)

    def counts(e):
        e = np.sort(e)
        return np.searchsorted(e, centres + half_width_ppm, "right") - np.searchsorted(e, centres - half_width_ppm, "left")

    ct = counts(te)
    cds = np.array([counts(d) for d in des], float) if des else np.zeros((1, len(ct)))
    cd = cds.mean(axis=0)
    k = int(np.argmax(ct - cd))
    c, n, dm = float(centres[k]), int(ct[k]), float(cd[k])
    # null for the largest excess: each decoy library in turn against the mean of the others
    null = [float(np.max(cds[j] - np.delete(cds, j, axis=0).mean(axis=0))) for j in range(len(cds))] \
        if len(cds) > 1 else [0.0]
    # the window is searched at about window/half_width independent positions
    n_pos = max(1.0, window_ppm / half_width_ppm)
    p = float(poisson.sf(n - 1, dm)) if dm > 0 else (0.0 if n > 0 else 1.0)
    inside = te[np.abs(te - c) <= half_width_ppm]
    ok = bool(p * n_pos < p_max and n - dm >= min_excess and n - dm > max(null) and len(inside) > 0)
    return {"offset_ppm": float(np.median(inside)) if ok else 0.0, "accepted": ok, "n_target": n,
            "decoy_mean": dm, "p": p, "p_adjusted": min(1.0, p * n_pos), "null_max_excess": max(null),
            "centre_ppm": c}


# Pentose residue (C5H8O4), as xylose: absent from mammalian N-glycans, so a composition
# carrying one is a verifiably false assignment in mammalian samples.
PENT_RESIDUE = 5 * ch.ATOMIC_MASS["C"] + 8 * H + 4 * ch.ATOMIC_MASS["O"]


def entrapment_library(targets: np.ndarray, ppm: float,
                       shift: float = PENT_RESIDUE) -> tuple[np.ndarray, int]:
    """Entrapment masses: every target mass plus one pentose residue.

    Entrapment masses within ``2 * ppm`` of any target are dropped, so a true glycan can never
    be scored as an entrapment discovery by coincidence. Returns the sorted library and the
    number dropped.
    """
    t = np.sort(np.asarray(targets, float))
    e = t + shift
    keep = best_errors(e, t) > 2 * ppm
    return np.sort(e[keep]), int((~keep).sum())


def entrapment_check(species_mass: np.ndarray, targets: np.ndarray, entrapment: np.ndarray,
                     shifts: Sequence[float], ppm: float,
                     alphas: Sequence[float] = (0.01, 0.05),
                     expansion: tuple[np.ndarray, np.ndarray] | None = None) -> dict:
    """Entrapment test of composition q-values.

    Target and entrapment masses are searched together as one library, with odd-H decoys built
    from the combined library, exactly as the ordinary search does for targets alone. Among
    species with q <= alpha, those whose nearest library mass is an entrapment mass are
    entrapment discoveries (N_E), the rest original-target discoveries (N_T). The false
    discovery proportion in the combined list is estimated by the "combined" method of Wen et
    al. (Nat. Methods 2025, 22, 1454-1463, doi:10.1038/s41592-025-02719-x),
    N_E (1 + 1/r) / (N_T + N_E), an upper-bound estimate under equal-chance assumptions, and the
    lower bound N_E / (N_T + N_E).

    r is the effective entrapment-to-target ratio: the number of chance matches of odd-H shifted
    species masses (which cannot be real glycans) to entrapment over those to target masses,
    so it reflects library density where the observed species lie, not library sizes.
    """
    t = np.sort(np.asarray(targets, float))
    e = np.sort(np.asarray(entrapment, float))
    sm = np.asarray(species_mass, float)
    if expansion is None:
        comb = np.sort(np.concatenate([t, e]))
        libs, _ = decoy_libraries(comb, shifts, ppm=ppm)
        scale = [len(comb) / max(len(lib), 1) for lib in libs]
        err_c = best_errors(sm, comb)
        q = qvalues(err_c, [best_errors(sm, lib) for lib in libs], max_ppm=ppm, scale=scale)
    else:
        # grouped FDR, as in the ordinary search: base targets + their entrapment form group 0,
        # the expansion's targets + their entrapment form group 1
        t1, e1 = (np.sort(np.asarray(x, float)) for x in expansion)
        q, _ = grouped_qvalues(sm, [np.concatenate([t, e]), np.concatenate([t1, e1])],
                               shifts, ppm)
        t = np.sort(np.concatenate([t, t1]))
        e = np.sort(np.concatenate([e, e1]))
    is_e = best_errors(sm, e) < best_errors(sm, t)
    q_shift = np.concatenate([sm + d for d in shifts])
    ht = best_errors(q_shift, t) <= ppm
    he = best_errors(q_shift, e) <= ppm
    n_rt, n_re = int(np.sum(ht & ~he)), int(np.sum(he & ~ht))
    r_eff = n_re / n_rt if n_rt else float("nan")
    out = {"n_target_masses": len(t), "n_entrapment_masses": len(e),
           "r_size": len(e) / len(t) if len(t) else float("nan"),
           "r_eff": r_eff, "r_chance_target": n_rt, "r_chance_entrapment": n_re, "alpha": {},
           "q": q, "is_entrapment": is_e}
    for a in alphas:
        disc = q <= a
        n_e = int(np.sum(disc & is_e))
        n_t = int(np.sum(disc & ~is_e))
        n = n_t + n_e
        comb_fdp = n_e * (1 + 1 / r_eff) / n if n and r_eff > 0 else float("nan")
        out["alpha"][a] = {"n_target": n_t, "n_entrapment": n_e,
                           "fdp_combined": comb_fdp,
                           "fdp_lower": n_e / n if n else float("nan")}
    return out


def grouped_qvalues(species_mass: np.ndarray, target_groups: Sequence[np.ndarray],
                    shifts: Sequence[float], ppm: float) -> tuple[np.ndarray, np.ndarray]:
    """Composition q-values with a separate false discovery rate for each target group.

    Group 0 is the base composition space; later groups are expansions (for example O-acetyl
    forms). Each group gets its own odd-H decoys, built from its own targets with decoys near
    that group's or any earlier group's targets removed. A species belongs to the group of its
    nearest target. Group 0's q-values are computed over all species, exactly as without the
    expansion, so adding a group cannot change a base call. A later group's q-values are
    computed over the species not explained at least as well by an earlier group (nearer, or no
    earlier match within ``ppm``), against that group's decoys only, so a large expansion
    cannot dilute the base space and the base space cannot hide chance matches in the
    expansion.

    Returns (q, group): q is nan where no target of any group lies within ``ppm``; group is -1
    there.
    """
    sm = np.asarray(species_mass, float)
    tg = [np.sort(np.asarray(t, float)) for t in target_groups]
    errs = np.vstack([best_errors(sm, t) if len(t) else np.full(sm.shape, np.inf) for t in tg])
    best = errs.min(axis=0)
    grp = np.where(best <= ppm, errs.argmin(axis=0), -1)
    q = np.full(sm.shape, np.nan)
    for g, t in enumerate(tg):
        if not len(t):
            continue
        earlier = np.sort(np.concatenate(tg[:g + 1]))
        libs = []
        for d in shifts:
            dec = t + d
            libs.append(np.sort(dec[best_errors(dec, earlier) > ppm]))
        scale = [len(t) / max(len(lib), 1) for lib in libs]
        if g == 0:
            pop = np.ones(sm.shape, bool)
        else:
            prev = errs[:g].min(axis=0)
            pop = (errs[g] < prev) | (prev > ppm)
        qg = np.full(sm.shape, np.nan)
        qg[pop] = qvalues(errs[g][pop], [best_errors(sm[pop], lib) for lib in libs],
                          max_ppm=ppm, scale=scale)
        sel = grp == g
        q[sel] = qg[sel]
    return q, grp
