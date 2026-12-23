"""Mass, drag, stability, fin flutter and flight, compiled with numba.

Everything is SI. A rocket is a vector `p` (see P), the assumptions about the
world are a vector `w` (see W), and a motor is (table, info).

Drag build-up      : component method (friction, nose, boat-tail, base, fin
                     edges, launch lug), after Niskanen's technical documentation.
Normal force and CP: Barrowman's subsonic method.
Fin flutter        : NACA TN 4197 criterion in its original (39.3 psi) form.
"""
import math
import numpy as np
from numba import njit, prange

P = {k: i for i, k in enumerate(
    "di tw rho_tube nose fine t_nose rho_nose nfin cr ct span sweep tf_min rho_fin G_fin "
    "edge rough paint boat_d boat_L lug ballast ext".split())}
W = {k: i for i, k in enumerate(
    "m_rec V_rec m_alt L_alt m_misc k_fric k_press k_base margin_min v_rail_min flutter_sf "
    "rail T0 p0 k_imp k_mass".split())}
OUT = {k: i for i, k in enumerate(
    "apogee vmax v_rail margin mass0 mass_b tf v_flutter cd80 D L xcg xcp t_apogee feasible amax".split())}

G0, R, GAM = 9.80665, 287.053, 1.4
LUG_D, LUG_L, LUG_DI = 0.005, 0.030, 0.0042
PAD = 0.020          # nose shoulder / tube overlap (m)


@njit(cache=True)
def nose_r(kind, s, r):
    """Radius at fraction s of nose length (s=0 tip) for unit length, base radius r."""
    k = int(kind)
    if k == 0:
        return r * s
    if k == 2:
        return r * math.sqrt(max(0.0, 1 - (1 - s) ** 2))
    if k == 3:                                   # Haack LD (von Karman)
        th = math.acos(max(-1.0, min(1.0, 1 - 2 * s)))
        return r * math.sqrt(max(0.0, (th - math.sin(2 * th) / 2) / math.pi))
    return 0.0


@njit(cache=True)
def nose_geom(kind, L, r):
    """volume, wetted area, area centroid from the tip"""
    n = 60
    V = A = M = 0.0
    k = int(kind)
    rho = (r * r + L * L) / (2 * r)              # tangent ogive radius
    r0 = 0.0
    for i in range(1, n + 1):
        s = i / n
        x = s * L
        r1 = (math.sqrt(max(0.0, rho * rho - (L - x) ** 2)) + r - rho) if k == 1 else nose_r(kind, s, r)
        dx = L / n
        V += math.pi * dx * (r0 * r0 + r0 * r1 + r1 * r1) / 3
        dA = math.pi * (r0 + r1) * math.hypot(dx, r1 - r0)
        A += dA
        M += dA * (x - dx / 2)
        r0 = r1
    return V, A, M / A


@njit(cache=True)
def cf_turb(Re, rough, L):
    """Turbulent flat-plate friction, limited below by surface roughness."""
    c = 1.48e-2 if Re < 1e4 else 1.0 / (1.50 * math.log(Re) - 5.6) ** 2
    return max(c, 0.032 * (rough / L) ** 0.2)


@njit(cache=True)
def geometry(p, w, mD, mL, mtot, tf):
    """Collects what drag, stability and mass need. Returns vector g."""
    di, tw, rt = p[0], p[1], p[2]
    D = di + 2 * tw
    r = D / 2
    Aref = math.pi * r * r
    Ln = p[4] * D
    Vn, An, xn = nose_geom(p[3], Ln, r)
    has_boat = p[18] > 0 and D > p[18] + 5e-4
    Lb = p[19] if has_boat else 0.0
    dB = p[18] if has_boat else D
    rec_L = w[1] / (math.pi * di * di / 4)
    # cylindrical tube: motor + payload bay + recovery bay + shoulder, less what sits in the tail
    Lt = mL - 0.005 - Lb + w[3] + rec_L + PAD + p[22]
    Ltot = Ln + Lt + Lb
    n, cr, ct, s, sw = p[7], p[8], p[9], p[10], p[11]
    Af = 0.5 * (cr + ct) * s
    At = math.pi * D * Lt
    slant = math.hypot(Lb, (D - dB) / 2)
    Ab = math.pi * (D + dB) / 2 * slant if has_boat else 0.0
    paint = p[17]
    m = np.zeros(12); x = np.zeros(12)
    m[0] = An * (p[5] * p[6] + paint);                 x[0] = xn
    # nose shoulder: a plug tube 20 mm long inside the body
    m[1] = math.pi * di * PAD * p[5] * p[6];           x[1] = Ln + PAD / 2
    m[2] = math.pi * (di + tw) * tw * Lt * rt + At * paint;  x[2] = Ln + Lt / 2
    m[3] = Ab * (tw * rt + paint);                     x[3] = Ln + Lt + Lb / 2
    xfr = Ln + Lt - cr                                  # root leading edge
    cm = (cr * cr + cr * ct + ct * ct) * 2 / (3 * (cr + ct))
    xfc = (sw * (cr + 2 * ct) + (cr * cr + cr * ct + ct * ct)) / (3 * (cr + ct))
    m[4] = n * Af * (tf * p[13] + 2 * paint);          x[4] = xfr + xfc
    m[5] = w[0];                                       x[5] = Ln + PAD + w[3] + rec_L / 2
    m[6] = w[2];                                       x[6] = Ln + PAD + w[3] / 2
    m[7] = w[4];                                       x[7] = xfr + cr / 2
    # centring rings and inner motor tube when the body is wider than the motor
    if di > mD + 1e-3:
        ring = 2 * math.pi / 4 * (di * di - mD * mD) * 0.0024 * 300.0
        m[8] = math.pi * (mD + 0.00073) * 0.00033 * mL * 680.0 + ring
    x[8] = Ln + Lt + Lb - mL / 2
    m[9] = p[21];                                      x[9] = 0.6 * Ln
    m[10] = 0.0004 * p[20];                            x[10] = Ln + 0.5 * Lt
    ms = 0.0; mx = 0.0
    for i in range(12):
        ms += m[i]; mx += m[i] * x[i]
    ms *= w[15]; mx *= w[15]
    xm = Ltot + 0.005 - mL / 2
    xcg = (mx + mtot * xm) / (ms + mtot)
    # Barrowman
    K = 1 + r / (s + r)
    lm = math.hypot(s, sw + ct / 2 - cr / 2)
    CNf = K * 4 * n * (s / D) ** 2 / (1 + math.sqrt(1 + (2 * lm / (cr + ct)) ** 2))
    xf = xfr + sw / 3 * (cr + 2 * ct) / (cr + ct) + ((cr + ct) - cr * ct / (cr + ct)) / 6
    CNb = 2 * ((dB / D) ** 2 - 1)
    q = D / dB
    xb = Ln + Lt + Lb / 3 * (1 + (1 - q) / (1 - q * q)) if has_boat else 0.0
    CN = 2 + CNf + CNb
    xcp = (2 * (Ln - Vn / Aref) + CNf * xf + CNb * xb) / CN
    g = np.zeros(24)
    g[0] = Aref; g[1] = D; g[2] = Ltot; g[3] = An + At + Ab; g[4] = 2 * n * Af
    g[5] = cm; g[6] = tf; g[7] = n * s * tf
    csw = math.cos(math.atan2(sw, s)); cte = math.cos(math.atan2(sw + ct - cr, s))
    g[8] = csw * csw; g[9] = cte * cte
    phi = math.atan2(r, Ln)
    g[10] = 0.8 * math.sin(phi) ** 2 if int(p[3]) == 0 else 0.0
    if has_boat:
        ratio = Lb / (D - dB)
        gam = 1.0 if ratio < 1 else (0.0 if ratio > 3 else (3 - ratio) / 2)
        g[11] = gam * (Aref - math.pi / 4 * dB * dB)
    g[12] = math.pi / 4 * dB * dB
    g[13] = min(math.pi / 4 * mD * mD, g[12])
    if p[20] > 0:
        a_ext = math.pi / 4 * (LUG_D ** 2 - LUG_DI ** 2 * max(1 - LUG_L / LUG_D, 0.0))
        g[14] = a_ext * max(1.3 - 0.3 * LUG_L / LUG_D, 1.0) * p[20]
        g[15] = math.pi * (LUG_D + LUG_DI) * LUG_L * p[20]
    g[16] = p[15]; g[17] = p[16]
    g[18] = ms; g[19] = xcg; g[20] = xcp; g[21] = CN; g[22] = mx; g[23] = xm
    return g


@njit(cache=True)
def drag_parts(g, w, v, burn, rho, T):
    """Returns (friction body, friction fins, nose+boat, fin edges, base, lug) as Cd on Aref."""
    a = math.sqrt(GAM * R * T)
    mu = 1.458e-6 * T ** 1.5 / (T + 110.4)
    M = max(v, 0.1) / a
    M2 = M * M
    kb, kf = 0.0, 0.0
    Re = rho * max(v, 0.1) * g[2] / mu
    comp = 1 - 0.1 * M2
    cb = cf_turb(Re, g[17], g[2]) * comp
    cf = cf_turb(rho * max(v, 0.1) * g[5] / mu, g[17], g[5]) * comp
    fB = g[2] / g[1]
    kb = w[5] * cb * (1 + 1 / (2 * fB)) * g[3] / g[0]
    kf = w[5] * cf * (1 + 2 * g[6] / g[5]) * g[4] / g[0]
    cbase = (0.12 + 0.13 * M2) * w[7]
    stag = 0.85 * (1 + M2 / 4 + M2 * M2 / 40)
    e = int(g[16])
    le = stag if e == 0 else (1 - min(M2, 0.81)) ** -0.417 - 1
    te = cbase if e == 0 else (cbase / 2 if e == 1 else 0.0)
    fins = w[6] * (le * g[8] + te * g[9]) * g[7] / g[0]
    nb = w[6] * g[10] + cbase * g[11] / g[0]
    base = cbase * (g[12] - (g[13] if burn else 0.0)) / g[0]
    lug = (w[6] * stag * g[14] + w[5] * cb * g[15]) / g[0]
    return kb, kf, nb, fins, base, lug


@njit(cache=True)
def cd(g, w, v, burn, rho, T):
    a, b, c, d, e, f = drag_parts(g, w, v, burn, rho, T)
    return a + b + c + d + e + f


@njit(cache=True)
def air(z, w):
    T = w[12] - 0.0065 * z
    pr = w[13] * (T / w[12]) ** 5.25588
    return pr / (R * T), T, pr


@njit(cache=True)
def thrust_at(tab, t, k):
    n = tab.shape[0]
    if t <= tab[0, 0]:
        return tab[0, 1] * k if tab[0, 0] > 0 and False else 0.0, 0.0
    if t >= tab[n - 1, 0]:
        return 0.0, tab[n - 1, 2]
    lo, hi = 0, n - 1
    while hi - lo > 1:
        m = (lo + hi) // 2
        if tab[m, 0] <= t:
            lo = m
        else:
            hi = m
    dt = tab[hi, 0] - tab[lo, 0]
    f = (t - tab[lo, 0]) / dt
    F = tab[lo, 1] + f * (tab[hi, 1] - tab[lo, 1])
    I = tab[lo, 2] + 0.5 * (tab[lo, 1] + F) * (t - tab[lo, 0])
    return F * k, I


@njit(cache=True)
def fly1d(g, w, tab, mprop, mtot, dt):
    """Vertical flight, RK4. Returns apogee, vmax, rail-exit speed, time, max accel."""
    Itot = tab[-1, 2]; tb = tab[-1, 0]
    z = v = t = 0.0
    vmax = vrail = amax = 0.0
    ms = g[18]

    def acc(t, z, v):
        F, I = thrust_at(tab, t, w[14])
        m = ms + mtot - mprop * I / Itot
        rho, T, _ = air(z, w)
        Dg = 0.5 * rho * v * abs(v) * g[0] * cd(g, w, abs(v), t < tb, rho, T)
        a = (F - Dg) / m - G0
        if z <= 0 and a < 0 and t < tb:
            a = 0.0
        return a

    while t < 60:
        h = dt
        if t < tb and t + h > tb:
            h = tb - t + 1e-12
        a1 = acc(t, z, v)
        a2 = acc(t + h / 2, z + h / 2 * v, v + h / 2 * a1)
        a3 = acc(t + h / 2, z + h / 2 * (v + h / 2 * a1), v + h / 2 * a2)
        a4 = acc(t + h, z + h * (v + h / 2 * a2), v + h * a3)
        zn = z + h * (v + h / 6 * (a1 + a2 + a3))
        vn = v + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        if vrail == 0.0 and zn >= w[11]:
            f = (w[11] - z) / (zn - z)
            vrail = v + f * (vn - v)
        if vn <= 0 and t > 0.3:
            f = v / (v - vn) if v > vn else 0.0
            z = z + 0.5 * f * h * v
            return z, vmax, vrail, t + f * h, amax
        z, v, t = zn, vn, t + h
        if v > vmax:
            vmax = v
        if a1 > amax:
            amax = a1
    return z, vmax, vrail, t, amax


@njit(cache=True)
def flutter_speed(cr, ct, s, tf, Gs, T, pr):
    c = 0.5 * (cr + ct)
    AR = s / c
    lam = ct / cr
    Gpsi, ppsi = Gs / 6894.757, pr / 6894.757
    a = math.sqrt(GAM * R * T)
    den = 39.3 * AR ** 3 / ((tf / cr) ** 3 * (AR + 2)) * (lam + 1) / 2 * (ppsi / 14.696)
    return a * math.sqrt(Gpsi / den)


@njit(cache=True)
def simulate(p, w, tab, info, dt=0.01):
    """Sizes fin thickness for flutter, flies the rocket, checks the constraints."""
    mD, mL, mprop, mtot = info[0], info[1], info[2], info[3]
    tf = p[12]
    out = np.zeros(16)
    rho, T, pr = air(0.0, w)
    for _ in range(6):
        g = geometry(p, w, mD, mL, mtot, tf)
        z, vmax, vrail, ta, am = fly1d(g, w, tab, mprop, mtot, dt)
        vf = flutter_speed(p[8], p[9], p[10], tf, p[14], T, pr)
        if vf >= w[10] * vmax * 0.9995:
            break
        tf = tf * (w[10] * vmax / vf) ** (2 / 3)
    margin = (g[20] - g[19]) / g[1]
    out[0] = z; out[1] = vmax; out[2] = vrail; out[3] = margin
    out[4] = g[18] + mtot; out[5] = g[18] + mtot - mprop
    out[6] = tf; out[7] = vf; out[8] = cd(g, w, 80.0, False, rho, T)
    out[9] = g[1]; out[10] = g[2]; out[11] = g[19]; out[12] = g[20]; out[13] = ta
    out[14] = 1.0 if (margin >= w[8] and vrail >= w[9]) else 0.0
    out[15] = am
    return out


@njit(cache=True, parallel=True)
def simulate_many(Pm, w, tab, info, dt=0.01):
    n = Pm.shape[0]
    out = np.zeros((n, 16))
    for i in prange(n):
        out[i] = simulate(Pm[i], w, tab, info, dt)
    return out


@njit(cache=True)
def fly3dof(p, w, tab, info, wind, rod_deg, dt=0.002, tf=0.0, keep=0):
    """Flight in a vertical plane with pitch and wind (weathercocking).

    `wind` is the speed at 10 m; the profile is a 1/7 power law. Returns apogee,
    drift at apogee, max angle of attack after the rail, and a trace.
    """
    mD, mL, mprop, mtot = info[0], info[1], info[2], info[3]
    if tf <= 0:
        tf = simulate(p, w, tab, info)[6]
    g = geometry(p, w, mD, mL, mtot, tf)
    ms, mx, xm = g[18], g[22], g[23]
    Itot = tab[-1, 2]; tb = tab[-1, 0]
    L = g[2]
    Alat = g[1] * L + p[7] / 2 * 0.0
    y = np.zeros(6)                 # x z vx vz theta(from vertical) q
    y[4] = math.radians(rod_deg)
    sn, cs = math.sin(y[4]), math.cos(y[4])
    t = 0.0
    trace = np.zeros((max(keep, 1), 7)); nk = 0
    amax_alpha = 0.0

    def rhs(t, y, onrail):
        F, I = thrust_at(tab, t, w[14])
        mm = mtot - mprop * I / Itot
        m = ms + mm
        xcg = (mx + mm * xm) / m
        Iy = ms * (L * L / 14 + g[1] ** 2 / 16) + ms * (mx / ms - xcg) ** 2 + mm * ((xm - xcg) ** 2 + mL * mL / 12)
        z = max(y[1], 0.0)
        rho, T, _ = air(z, w)
        wx = wind * (max(z, 0.5) / 10.0) ** (1 / 7)
        ux, uz = math.sin(y[4]), math.cos(y[4])
        rx, rz = y[2] - wx, y[3]
        V = math.hypot(rx, rz)
        va = rx * ux + rz * uz                       # axial
        vn = rx * uz - rz * ux                       # normal
        al = math.atan2(vn, max(va, 1e-6)) if V > 1e-6 else 0.0
        q = 0.5 * rho * V * V
        CA = cd(g, w, V, t < tb, rho, T)
        CNn = g[21] * math.sin(al) * math.cos(al) + 1.1 * Alat / g[0] * math.sin(al) * abs(math.sin(al))
        N = q * g[0] * CNn
        Ax = q * g[0] * CA * (1 if va > 0 else -1)
        fx = (F - Ax) * ux - N * uz
        fz = (F - Ax) * uz + N * ux - m * G0
        # stability moment about the CG plus aerodynamic pitch damping
        arm = g[20] - xcg
        Mz = -N * arm * (-1.0)
        damp = 0.5 * rho * V * g[0] * g[21] * arm * arm * y[5]
        d = np.zeros(6)
        if onrail:
            a = max((fx * sn + fz * cs) / m, 0.0) if t < tb else 0.0
            d[0] = y[2]; d[1] = y[3]; d[2] = a * sn; d[3] = a * cs
        else:
            d[0] = y[2]; d[1] = y[3]; d[2] = fx / m; d[3] = fz / m
            d[4] = y[5]; d[5] = (Mz - damp) / Iy
        return d, al

    while t < 60:
        onrail = math.hypot(y[0], y[1]) < w[11]
        h = dt
        if t < tb and t + h > tb:
            h = tb - t + 1e-12
        k1, al = rhs(t, y, onrail)
        k2, _ = rhs(t + h / 2, y + h / 2 * k1, onrail)
        k3, _ = rhs(t + h / 2, y + h / 2 * k2, onrail)
        k4, _ = rhs(t + h, y + h * k3, onrail)
        yn = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if not onrail and t < tb and abs(al) > amax_alpha:
            amax_alpha = abs(al)
        if keep and nk < keep:
            trace[nk, 0] = t; trace[nk, 1:7] = y; nk += 1
        if yn[3] <= 0 and t > 0.3 and not onrail:
            f = y[3] / (y[3] - yn[3])
            return y[1] + 0.5 * f * h * y[3], y[0], math.degrees(amax_alpha), trace[:nk]
        y = yn; t += h
    return y[1], y[0], math.degrees(amax_alpha), trace[:nk]
