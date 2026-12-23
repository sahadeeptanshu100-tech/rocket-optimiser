"""Reruns every experiment in the paper. Usage: python scripts/run_all.py [rest] [continuous] [factorial]"""
import json, pathlib, sys, time
import numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from rocketsim import *
from rocketsim.search import *
from scipy.optimize import differential_evolution
from numba import njit, prange
OUTD = ROOT / "results"; OUTD.mkdir(exist_ok=True)
base, L = level_table(); ix0 = indices(BASELINE); w0 = world(); MOT = "C6-BP"; mot = load_motor(MOT)
F = len(NAMES)


def row(d, w=w0, m=mot):
    o = simulate(to_vector(d), w, *m)
    return {k: float(o[i]) for k, i in OUT.items()}


def factorial_run():
    N = int(np.prod(SIZES)); step = 100_000; best = []; hist = np.zeros(80); feas = 0
    t0 = time.time()
    for k in range(0, N, step):
        r = factorial(k, min(N, k + step), SIZES, base, L, w0, *mot, 0.04)
        top = np.argsort(-r)[:300]; best += [(float(r[i]), int(k + i)) for i in top]
        best = sorted(best, reverse=True)[:300]
        ok = r[r > 0]; feas += len(ok); hist += np.histogram(ok, bins=80, range=(0, 800))[0]
        print(k, best[0][0], round(time.time() - t0), flush=True)
    rows = [dict(rank=i + 1, apogee_dt004=a, **describe(unrank(k, SIZES))) for i, (a, k) in enumerate(best)]
    pd.DataFrame(rows).to_csv(OUTD / "factorial_top300.csv", index=False)
    json.dump(dict(designs=N, feasible=int(feas), best_m=float(row(describe(unrank(best[0][1], SIZES)))['apogee']), hist=hist.tolist(), bin_m=10, seconds=time.time() - t0),
              open(OUTD / "factorial_summary.json", "w"))


def ofat_table():
    rows = []
    for f, lv in FACTORS.items():
        for l in lv:
            rows.append(dict(factor=f, level=l, is_baseline=l == BASELINE[f], **row({**BASELINE, f: l})))
    pd.DataFrame(rows).to_csv(OUTD / "ofat.csv", index=False)


@njit(parallel=True)
def many_starts(starts, w, tab, info, base, L, sizes):
    ends = starts.copy(); vals = np.zeros(len(starts)); ns = np.zeros(len(starts))
    for i in prange(len(starts)):
        ix, v, _, n = stepwise(starts[i], np.arange(len(sizes)), sizes, base, L, w, tab, info)
        ends[i] = ix; vals[i] = v; ns[i] = n
    return ends, vals, int(ns.sum())


def strategies():
    rows = []; designs = {}
    for m in motor_names():
        mt = load_motor(m); mp = mt[1][2] * 1e3
        b, g, s0 = ofat(ix0, SIZES, base, L, w0, *mt)
        sx, ss, s1, n = stepwise(ix0, np.arange(F), SIZES, base, L, w0, *mt)
        # joint search: many random starts, best one polished by paired changes
        rng = np.random.default_rng(5)
        starts = np.array([[rng.integers(k) for k in SIZES] for _ in range(1500)])
        ends, vals, pn = many_starts(starts, w0, *mt, base, L, SIZES)
        px, ps = ix0, -1.0
        for i in np.argsort(-vals)[:3]:
            q = pairwise(ends[i], SIZES, base, L, w0, *mt); pn += q[2]
            if q[1] > ps:
                px, ps = q[0], q[1]
        for sname, ix, nsim in (("Baseline", ix0, 1), ("Stacked winners", b, int(SIZES.sum()) - F + 1),
                                ("Step by step", sx, n), ("Joint optimum", px, pn)):
            d = describe(ix); r = row(d, m=mt); designs[f"{m}|{sname}"] = d
            rows.append(dict(motor=m, strategy=sname, simulations=nsim, m_per_g=r["apogee"] / mp,
                             additive_prediction=s0 + g.sum(), **r))
    pd.DataFrame(rows).to_csv(OUTD / "strategies.csv", index=False)
    json.dump(designs, open(OUTD / "strategy_designs.json", "w"), indent=1)


@njit(parallel=True)
def many_baselines(ixs, orders, best, w, tab, info, base, L, sizes):
    out = np.zeros((len(ixs), 5))
    for i in prange(len(ixs)):
        b, g, s0 = ofat(ixs[i], sizes, base, L, w, tab, info)
        sx, ss, s1, n = stepwise(ixs[i], orders[i], sizes, base, L, w, tab, info)
        out[i, 0] = s0; out[i, 1] = score(b, base, L, w, tab, info, 0.02)
        out[i, 2] = s1; out[i, 3] = ss; out[i, 4] = n
    return out


def baselines(n=1000):
    rng = np.random.default_rng(7); ixs = []
    while len(ixs) < n:
        ix = np.array([rng.integers(s) for s in SIZES])
        if score(ix, base, L, w0, *mot, 0.02) > 0:
            ixs.append(ix)
    ixs = np.array(ixs); orders = np.array([rng.permutation(F) for _ in ixs])
    r = many_baselines(ixs, orders, 0.0, w0, *mot, base, L, SIZES)
    pd.DataFrame(r, columns="base stack one_pass stepwise n_step".split()).to_csv(OUTD / "random_baselines.csv", index=False)


@njit(parallel=True)
def many_worlds(ws, ix0, starts, tabs, infos, base, L, sizes):
    out = np.zeros((len(ws), 5))
    for i in prange(len(ws)):
        a = (ws[i], tabs, infos)
        b, g, s0 = ofat(ix0, sizes, base, L, ws[i], tabs, infos)
        out[i, 0] = s0; out[i, 1] = score(b, base, L, ws[i], tabs, infos, 0.02)
        px, ps, n = pairwise(ix0, sizes, base, L, ws[i], tabs, infos)
        qx, qs, _, n2 = stepwise(b, np.arange(len(sizes)), sizes, base, L, ws[i], tabs, infos)
        top = max(ps, qs)
        for k in range(len(starts)):
            top = max(top, stepwise(starts[k], np.arange(len(sizes)), sizes, base, L, ws[i], tabs, infos)[1])
        out[i, 2] = top
        sx, ss, s1, n3 = stepwise(ix0, np.arange(len(sizes)), sizes, base, L, ws[i], tabs, infos)
        out[i, 3] = ss; out[i, 4] = s1
    return out


def worlds(n=200):
    rng = np.random.default_rng(11); U = rng.uniform; ks = []
    for _ in range(n):
        ks.append(dict(m_rec=U(.005, .010), m_alt=U(.004, .016), k_fric=U(.75, 1.25), k_press=U(.75, 1.25),
                       k_base=U(.75, 1.25), margin_min=U(1.0, 1.8), flutter_sf=U(1.0, 2.0),
                       T0=U(283, 313), k_imp=U(.93, 1.07), k_mass=U(.9, 1.15)))
    ws = np.array([world(**k) for k in ks])
    starts = np.array([[rng.integers(k) for k in SIZES] for _ in range(30)])
    r = many_worlds(ws, ix0, starts, *mot, base, L, SIZES)
    pd.concat([pd.DataFrame(ks), pd.DataFrame(r, columns="base stack joint stepwise one_pass".split())], axis=1).to_csv(OUTD / "random_assumptions.csv", index=False)


# --- continuous design space ------------------------------------------------------------
# Practical floors: nose at least 2 diameters long (blunter noses break the drag model) and a
# 30 mm glue line per fin (short attachments failed in published flight tests).
LO = np.array([18.4, 2.0, 12, 30, .2, 0.0, 0, 0, 0, 0, 0, 0, 0]); HI = np.array([24.1, 6, 50, 80, 1.0, 1.0, 40, 150, 4, 5, 2, 2, 4])
CK = ["bore_mm", "nose_fineness", "span_mm", "root_chord_mm", "taper", "sweep", "ballast_g", "extension_mm",
      "tube", "fin", "n34", "boat", "finish"]


def cont_design(x):
    c = lambda v, k: min(int(v), k - 1)
    d = {"Tube material": list(TUBE)[c(x[8], 4)], "Fin material": list(FIN)[c(x[9], 5)], "Nose shape": "Von Karman",
         "Nose length / diameter": x[1], "Body bore (mm)": x[0], "Fin count": 3 + c(x[10], 2), "Fin span (mm)": x[2],
         "Fin planform": (x[4], x[5]), "Root chord (mm)": x[3], "Fin edge": "Airfoil",
         "Finish": list(FINISH)[c(x[12], 4)], "Boat-tail": ["None", "25 mm"][c(x[11], 2)], "Launch guide": "Tower",
         "Nose ballast (g)": x[6], "Body extension (mm)": x[7]}
    return d


def continuous(seeds=4, m=MOT, tag=""):
    mt = load_motor(m)

    def f(x):
        o = simulate(to_vector(cont_design(x)), w0, *mt, 0.03)
        pen = 400 * max(0, w0[8] - o[3]) + 20 * max(0, w0[9] - o[2])
        return -o[0] + pen + (20 if pen > 0 else 0)
    rows = []
    for s in range(seeds):
        r = differential_evolution(f, list(zip(LO, HI)), seed=s, popsize=10, maxiter=250, tol=1e-7, polish=False)
        d = cont_design(r.x)
        rows.append(dict(motor=m, seed=s, evaluations=r.nfev, **{k: v for k, v in d.items() if k != "Fin planform"},
                         taper=r.x[4], sweep=r.x[5], **row(d, m=mt)))
        print(m, s, rows[-1]["apogee"], r.nfev, flush=True)
    pd.DataFrame(rows).to_csv(OUTD / f"continuous{tag}.csv", index=False)


def by_fin_material():
    """Best freely sized rocket for each fin material."""
    f = lambda x: -(lambda o: o[0] - 400 * max(0, w0[8] - o[3]) - 20 * max(0, w0[9] - o[2]))(
        simulate(to_vector(cont_design(x)), w0, *mot, 0.03))
    rows = []
    for i, n in enumerate(FIN):
        lo, hi = LO.copy(), HI.copy(); lo[9], hi[9] = i + .01, i + .02
        x = differential_evolution(f, list(zip(lo, hi)), seed=0, popsize=8, maxiter=160, tol=1e-7, polish=False).x
        d = cont_design(x); r = row(d)
        rows.append(dict(fin=n, apogee=r["apogee"], margin=r["margin"], tf_mm=r["tf"] * 1e3, span=x[2], root=x[3], taper=x[4],
                         sweep=x[5], tube=d["Tube material"], bore=x[0], finish=d["Finish"], ballast=x[6], ext=x[7]))
    pd.DataFrame(rows).to_csv(OUTD / "best_by_fin_material.csv", index=False)


def sobol(n=16384):
    """First-order and total effects of each factor on unconstrained peak height."""
    rng = np.random.default_rng(3)
    A = np.column_stack([rng.integers(s, size=n) for s in SIZES]); Bm = np.column_stack([rng.integers(s, size=n) for s in SIZES])
    f = lambda I: simulate_many(np.array([decode(i, base, L) for i in I]), w0, *mot, 0.03)[:, 0]
    fA, fB = f(A), f(Bm); V = np.var(np.r_[fA, fB]); rows = []
    for j in range(F):
        C = A.copy(); C[:, j] = Bm[:, j]; fC = f(C)
        s1 = V - 0.5 * (fB - fC) ** 2; st = 0.5 * (fA - fC) ** 2
        rows.append(dict(factor=NAMES[j], first=s1.mean() / V, first_se=s1.std() / V / n ** .5,
                         total=st.mean() / V, total_se=st.std() / V / n ** .5))
    pd.DataFrame(rows).to_csv(OUTD / "sobol.csv", index=False)


def stability_rule():
    """Repeats the comparison with the stability limit removed, to see where the loss comes from."""
    rng = np.random.default_rng(5); starts = np.array([[rng.integers(k) for k in SIZES] for _ in range(300)]); rows = []
    for m in motor_names():
        mt = load_motor(m)
        for tag, w in (("on", w0), ("off", world(margin_min=-99.0))):
            b, g, s0 = ofat(ix0, SIZES, base, L, w, *mt)
            ends, vals, _ = many_starts(starts, w, *mt, base, L, SIZES)
            best = max(pairwise(ends[i], SIZES, base, L, w, *mt)[1] for i in np.argsort(-vals)[:2])
            st = score(b, base, L, w, *mt, 0.02)
            rows.append(dict(motor=m, stability_rule=tag, stack=st, joint=best, gap_pct=100 * (best / st - 1)))
    pd.DataFrame(rows).to_csv(OUTD / "stability_rule.csv", index=False)


if __name__ == "__main__":
    todo = sys.argv[1:] or ["rest", "continuous", "factorial"]
    if "rest" in todo:
        for f in (ofat_table, strategies, baselines, worlds, sobol, stability_rule):
            t = time.time(); f(); print(f.__name__, round(time.time() - t, 1), "s", flush=True)
    if "continuous" in todo:
        continuous(); by_fin_material()
    if "factorial" in todo:
        factorial_run()
