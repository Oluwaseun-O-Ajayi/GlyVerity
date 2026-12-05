"""Discover recurring mass offsets between co-eluting species, with a time-shift decoy.

An ion formed in the source from a molecule (an adduct, a cluster, a fragment) elutes exactly
with it, and the same chemistry gives the same mass offset for every molecule that forms it.
So an offset seen between co-eluting species on several different parents points to an
unlisted relation. Unrelated species also co-elute and can share an offset by chance, more so
in dense mass regions. The decoy repeats the search after pairing each species with species
eluting a fixed time later or earlier (never co-eluting with it), which keeps the mass
distribution and changes only co-elution; the number of offsets recurring on k or more
parents in the decoys estimates how many target offsets recur that often by chance.

Offsets equal to a relation the grouping already knows, or to a sugar residue difference
(biosynthetic neighbours are different molecules, not ion forms), are excluded.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np


@dataclass
class Offset:
    delta: float  # Da, weaker species minus stronger species
    n_parents: int
    examples: list[tuple[float, float]]  # (parent neutral mass, parent rt)


def _pairs(mass: np.ndarray, rt: np.ndarray, inten: np.ndarray, rt_tol: float, shift: float,
           lo: float, hi: float, parent_ok: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(delta, parent index) for species pairs within ``rt_tol`` after shifting the partner's
    time by ``shift``; the stronger of the two is the parent, delta = weaker minus stronger.
    Also returns the child (weaker) index of each pair."""
    order = np.argsort(rt)
    rts = rt[order]
    deltas, parents, children = [], [], []
    for i in range(len(mass)):
        a = np.searchsorted(rts, rt[i] + shift - rt_tol, side="left")
        b = np.searchsorted(rts, rt[i] + shift + rt_tol, side="right")
        for j in order[a:b]:
            if j == i:
                continue
            if inten[i] >= inten[j]:
                p, c = i, j
            else:
                p, c = j, i
            if not parent_ok[p]:
                continue
            d = mass[c] - mass[p]
            if lo <= abs(d) <= hi:
                deltas.append(d)
                parents.append(p)
                children.append(c)
    return np.asarray(deltas), np.asarray(parents, int), np.asarray(children, int)


def _clusters(deltas: np.ndarray, parents: np.ndarray, tol: float,
              children: np.ndarray | None = None) -> list[tuple[float, set, set]]:
    """Group sorted deltas into windows no wider than 2 * ``tol`` Da (greedy from the lowest);
    returns (median delta, set of parents, set of children) per window. A pair seen from both
    partners counts once, because parents are kept as a set."""
    if deltas.size == 0:
        return []
    o = np.argsort(deltas)
    d, p = deltas[o], parents[o]
    c = children[o] if children is not None else np.full(d.size, -1)
    out, start = [], 0
    for k in range(1, d.size + 1):
        if k == d.size or d[k] - d[start] > 2 * tol:
            out.append((float(np.median(d[start:k])), set(p[start:k].tolist()),
                        set(c[start:k].tolist())))
            start = k
    return out


def discover_offsets(mass: Sequence[float], rt: Sequence[float], inten: Sequence[float],
                     known: Sequence[float], rt_tol: float = 0.08, tol: float = 0.005,
                     lo: float = 2.5, hi: float = 400.0,
                     shifts: Sequence[float] = (-3.0, -2.0, -1.0, 1.0, 2.0, 3.0),
                     fdr: float = 0.05, min_parents: int = 3,
                     parent_ok: Sequence[bool] | None = None) -> tuple[list[Offset], dict]:
    """Offsets between co-eluting species that recur on enough distinct parents to pass ``fdr``.

    For each count k >= ``min_parents``, the chance share is the mean number of decoy offsets
    with k or more parents over the number of target offsets with k or more parents; the
    smallest k with chance share <= ``fdr`` is the threshold. ``parent_ok`` limits which species
    may be parents (e.g. those matching a glycan composition), in target and decoys alike, so
    ladders of background ions (polymer repeat units) are not learned as glycan ion forms.
    Offsets below ``lo`` (isotope and charge artefacts) are not considered. Returns the
    accepted offsets (largest parent count first) and a summary dict.
    """
    m = np.asarray(mass, float)
    t = np.asarray(rt, float)
    w = np.asarray(inten, float)
    kn = np.asarray(sorted(known), float)
    ok = np.ones(m.size, bool) if parent_ok is None else np.asarray(parent_ok, bool)

    def offsets(shift: float) -> list[tuple[float, set]]:
        d, p, c = _pairs(m, t, w, rt_tol, shift, lo, hi, ok)
        if kn.size and d.size:
            i = np.clip(np.searchsorted(kn, d), 1, kn.size - 1) if kn.size > 1 else np.zeros(d.size, int)
            near = np.minimum(np.abs(d - kn[np.maximum(i - 1, 0)]), np.abs(d - kn[i]))
            keep = near > tol
            d, p, c = d[keep], p[keep], c[keep]
        return _clusters(d, p, tol, c)

    target = offsets(0.0)
    decoys = [offsets(s) for s in shifts]
    t_counts = np.array([len(ps) for _, ps, _ in target])
    d_counts = [np.array([len(ps) for _, ps, _ in dc]) for dc in decoys]
    max_k = int(t_counts.max()) if t_counts.size else 0
    threshold, share_at = None, {}
    for k in range(min_parents, max_k + 1):
        n_t = int((t_counts >= k).sum())
        n_d = float(np.mean([(dc >= k).sum() for dc in d_counts])) if d_counts else 0.0
        share_at[k] = (n_t, n_d)
        if n_t and n_d / n_t <= fdr and threshold is None:
            threshold = k
    accepted = []
    if threshold is not None:
        kept = [(delta, set(ps), cs) for delta, ps, cs in target if len(ps) >= threshold]
        # an offset whose parents are themselves ions at another accepted offset (a composite,
        # e.g. an ion of an ion) loses those parents; drop offsets left below the threshold and
        # repeat until stable
        while True:
            child_of_other = [set().union(*(cs for j, (_, _, cs) in enumerate(kept) if j != i))
                              for i in range(len(kept))]
            nxt = [(delta, ps - child_of_other[i], cs) for i, (delta, ps, cs) in enumerate(kept)]
            nxt = [x for x in nxt if len(x[1]) >= threshold]
            if len(nxt) == len(kept) and all(len(a[1]) == len(b[1]) for a, b in zip(nxt, kept)):
                break
            kept = nxt
        for delta, ps, _ in kept:
            top = sorted(ps, key=lambda i: -w[i])[:5]
            accepted.append(Offset(delta, len(ps), [(float(m[i]), float(t[i])) for i in top]))
    accepted.sort(key=lambda o: -o.n_parents)
    top = sorted(((delta, len(ps)) for delta, ps, _ in target), key=lambda x: -x[1])[:15]
    return accepted, {"threshold": threshold, "counts": share_at, "top": top}
