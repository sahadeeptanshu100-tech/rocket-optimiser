"""Checks of the simulator. Run: python -m pytest tests"""
import math, pathlib, sys
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from rocketsim import *
from rocketsim.model import geometry, fly1d, cd, air, thrust_at, fly3dof, nose_geom, G0
from rocketsim.search import level_table, decode, describe, indices, SIZES

w = world(); mot = load_motor("C6-BP"); p = to_vector(BASELINE); info = mot[1]


def test_rocket_equation():
    """No drag, constant thrust: burnout speed = ve ln(m0/m1) - g t."""
    tb, F, mp, m0 = 1.5, 30.0, 0.012, 0.06
    tab = np.array([[0, F, 0], [tb, F, F * tb]], float); w2 = world(k_fric=0, k_press=0, k_base=0)
    g = geometry(p, w2, info[0], info[1], info[3], 0.002); g[18] = m0 - info[3]
    z, vmax, *_ = fly1d(g, w2, tab, mp, info[3], 0.002)
    ve = F * tb / mp
    exact = ve * math.log(m0 / (m0 - mp)) - G0 * tb
    assert abs(vmax / exact - 1) < 2e-3


def test_against_adaptive_integrator():
    """Same equations through an independent 8th-order adaptive solver."""
    o = simulate(p, w, *mot, 0.002); tab = mot[0]
    g = geometry(p, w, info[0], info[1], info[3], o[6]); tb = tab[-1, 0]

    def f(t, y, burn):
        F, I = thrust_at(tab, t, 1.0) if burn else (0.0, tab[-1, 2])
        rho, T, _ = air(y[0], w); m = g[18] + info[3] - info[2] * I / tab[-1, 2]
        a = (F - 0.5 * rho * y[1] ** 2 * g[0] * cd(g, w, y[1], burn, rho, T)) / m - G0
        return [y[1], max(a, 0) if y[0] <= 0 and burn else a]
    a = solve_ivp(f, (0, tb), [0, 0], args=(True,), method="DOP853", rtol=1e-9, atol=1e-9, max_step=0.005)
    top = lambda t, y, b: y[1]
    top.terminal = True; top.direction = -1
    b = solve_ivp(f, (tb, 60), a.y[:, -1], args=(False,), method="DOP853", rtol=1e-10, atol=1e-10, events=top)
    assert abs(o[0] - b.y[0, -1]) < 0.05


def test_step_size():
    ref = simulate(p, w, *mot, 0.0005)[0]
    assert abs(simulate(p, w, *mot, 0.02)[0] - ref) < 0.1 and abs(simulate(p, w, *mot, 0.01)[0] - ref) < 0.05


def test_plane_flight_reduces_to_vertical():
    assert abs(fly3dof(p, w, *mot, 0.0, 0.0, 0.002)[0] - simulate(p, w, *mot, 0.002)[0]) < 0.1


def test_nose_shapes():
    V, A, _ = nose_geom(0, 0.06, 0.01)
    assert abs(V / (math.pi * 1e-4 * 0.06 / 3) - 1) < 1e-6 and abs(A / (math.pi * 0.01 * math.hypot(0.01, 0.06)) - 1) < 1e-6
    assert abs(nose_geom(2, 0.06, 0.01)[0] / (2 / 3 * math.pi * 1e-4 * 0.06) - 1) < 1e-3
    assert abs(nose_geom(3, 0.06, 0.01)[0] / (0.5 * math.pi * 1e-4 * 0.06) - 1) < 2e-3   # von Karman volume


def test_decode_matches_design_names():
    base, L = level_table(); rng = np.random.default_rng(0)
    for _ in range(100):
        ix = np.array([rng.integers(s) for s in SIZES])
        assert np.allclose(decode(ix, base, L), to_vector(describe(ix)))
