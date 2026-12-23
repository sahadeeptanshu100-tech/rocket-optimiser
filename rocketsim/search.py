"""Search over the discrete design choices: full factorial, one-at-a-time, stacking, step-by-step."""
import numpy as np
from numba import njit, prange
from .model import simulate, geometry
from .design import FACTORS, NAMES, BASELINE, to_vector

SIZES = np.array([len(v) for v in FACTORS.values()])


def level_table():
    """L[f, l, :] holds the parameters set by level l of factor f, NaN elsewhere."""
    base = to_vector(BASELINE)
    L = np.full((len(SIZES), SIZES.max(), len(base)), np.nan)
    for i, (f, lv) in enumerate(FACTORS.items()):
        vs = np.array([to_vector({**BASELINE, f: l}) for l in lv])
        ch = np.ptp(vs, axis=0) > 0
        L[i, :len(lv), ch] = vs[:, ch].T
    return base, L


@njit(cache=True)
def decode(ix, base, L):
    p = base.copy()
    for f in range(len(ix)):
        for j in range(len(p)):
            x = L[f, ix[f], j]
            if x == x:
                p[j] = x
    return p


@njit(cache=True)
def unrank(k, sizes):
    ix = np.zeros(len(sizes), np.int64)
    for f in range(len(sizes) - 1, -1, -1):
        ix[f] = k % sizes[f]
        k //= sizes[f]
    return ix


@njit(cache=True)
def score(ix, base, L, w, tab, info, dt):
    """Peak height if every constraint holds, otherwise -1."""
    p = decode(ix, base, L)
    g = geometry(p, w, info[0], info[1], info[3], p[12])
    if (g[20] - g[19]) / g[1] < w[8]:
        return -1.0                       # thicker fins only move the CG aft
    o = simulate(p, w, tab, info, dt)
    return o[0] if o[14] > 0 else -1.0


@njit(cache=True, parallel=True)
def factorial(k0, k1, sizes, base, L, w, tab, info, dt=0.02):
    out = np.zeros(k1 - k0, np.float32)
    for i in prange(k1 - k0):
        out[i] = score(unrank(k0 + i, sizes), base, L, w, tab, info, dt)
    return out


@njit(cache=True)
def ofat(ix0, sizes, base, L, w, tab, info, dt=0.02):
    """Best feasible level of each factor, changing one at a time from ix0.
    Returns the stacked choice and each factor's gain."""
    s0 = score(ix0, base, L, w, tab, info, dt)
    best = ix0.copy(); gain = np.zeros(len(sizes))
    for f in range(len(sizes)):
        b = s0
        for l in range(sizes[f]):
            if l == ix0[f]:
                continue
            t = ix0.copy(); t[f] = l
            s = score(t, base, L, w, tab, info, dt)
            if s > b:
                b = s; best[f] = l
        gain[f] = b - s0
    return best, gain, s0


@njit(cache=True)
def stepwise(ix0, order, sizes, base, L, w, tab, info, dt=0.02, max_rounds=20):
    """Coordinate ascent: keep each improvement before testing the next factor."""
    ix = ix0.copy(); s = score(ix, base, L, w, tab, info, dt); n = 0; first = s
    for r in range(max_rounds):
        changed = False
        for f in order:
            for l in range(sizes[f]):
                if l == ix[f]:
                    continue
                t = ix.copy(); t[f] = l
                v = score(t, base, L, w, tab, info, dt); n += 1
                if v > s + 1e-9:
                    s = v; ix = t; changed = True
        if r == 0:
            first = s
        if not changed:
            break
    return ix, s, first, n


@njit(cache=True)
def pairwise(ix0, sizes, base, L, w, tab, info, dt=0.02, max_rounds=20):
    """Ascent that also tries every change of two factors together."""
    F = len(sizes)
    ix, s, _, n = stepwise(ix0, np.arange(F), sizes, base, L, w, tab, info, dt)
    for r in range(max_rounds):
        bs = s; bix = ix.copy()
        for f in range(F):
            for g in range(f + 1, F):
                for a in range(sizes[f]):
                    for b in range(sizes[g]):
                        if a == ix[f] and b == ix[g]:
                            continue
                        t = ix.copy(); t[f] = a; t[g] = b
                        v = score(t, base, L, w, tab, info, dt); n += 1
                        if v > bs + 1e-9:
                            bs = v; bix = t
        if bs <= s + 1e-9:
            break
        ix, s, _, m = stepwise(bix, np.arange(F), sizes, base, L, w, tab, info, dt); n += m
    return ix, s, n


def describe(ix):
    return {f: FACTORS[f][i] for f, i in zip(NAMES, ix)}


def indices(d):
    return np.array([FACTORS[f].index(d[f]) for f in NAMES])
