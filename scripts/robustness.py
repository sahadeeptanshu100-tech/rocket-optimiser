"""Flies the main rockets in 2000 random launch conditions each (same draws for every rocket)."""
import json, pathlib, sys
import numpy as np, pandas as pd
from numba import njit, prange
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from rocketsim import *
from rocketsim.model import fly3dof, simulate


@njit(parallel=True)
def many(p, tf, ws, wind, rod, tab, info):
    out = np.zeros((len(ws), 3))
    for i in prange(len(ws)):
        z, x, al, _ = fly3dof(p, ws[i], tab, info, wind[i], rod[i], 0.004, tf, 0)
        out[i, 0] = z; out[i, 1] = x; out[i, 2] = al
    return out


def main(n=2000):
    rng = np.random.default_rng(21); mot = load_motor("C6-BP"); w0 = world()
    ws = np.array([world(k_fric=f, k_press=p, k_base=b, k_imp=i, k_mass=m, T0=T) for f, p, b, i, m, T in zip(
        rng.normal(1, .08, n), rng.normal(1, .10, n), rng.normal(1, .10, n), rng.normal(1, .025, n),
        rng.normal(1, .03, n), rng.uniform(288, 308, n))])
    wind = rng.uniform(0, 8, n); rod = rng.normal(0, 2, n)
    designs = json.loads((ROOT / "results" / "main_designs.json").read_text()); cols = {}
    for name, d in designs.items():
        d = dict(d)
        if isinstance(d["Fin planform"], list):
            d["Fin planform"] = tuple(d["Fin planform"])
        p = to_vector(d); tf = simulate(p, w0, *mot)[6]
        r = many(p, tf, ws, wind, rod, *mot)
        cols[name + "|apogee"] = r[:, 0]; cols[name + "|drift"] = r[:, 1]; cols[name + "|alpha"] = r[:, 2]
    df = pd.DataFrame({"wind": wind, "rod_deg": rod, **cols}); df.to_csv(ROOT / "results" / "robustness.csv", index=False)
    a = df.filter(like="apogee"); print(a.describe(percentiles=[.05, .5, .95]).round(1).to_string())


if __name__ == "__main__":
    main()
