"""Materials, the 14 design choices ("factors") and their levels."""
import numpy as np
from .model import P, W

# name: density kg/m3, thinnest practical wall m
TUBE = {"Kraft paper": (680, 0.33e-3), "Printed PLA": (1240, 0.80e-3),
        "Fibreglass": (1850, 0.30e-3), "Carbon fibre": (1580, 0.30e-3)}
# name: density, thinnest practical sheet m, in-plane shear modulus Pa
FIN = {"Balsa": (170, 1.6e-3, 0.16e9), "Basswood": (415, 0.8e-3, 0.51e9),
       "Printed PLA": (1240, 1.2e-3, 1.2e9), "Fibreglass": (1850, 0.5e-3, 4.5e9),
       "Carbon fibre": (1580, 0.5e-3, 5.0e9)}
NOSE = {"Cone": 0, "Ogive": 1, "Ellipsoid": 2, "Von Karman": 3}
EDGE = {"Square": 0, "Rounded": 1, "Airfoil": 2}
# name: equivalent roughness m, coating kg/m2
FINISH = {"Bare": (150e-6, 0.0), "One coat": (60e-6, 0.03),
          "Sanded paint": (20e-6, 0.06), "Polished": (2e-6, 0.09)}
# name: tip/root chord, leading-edge sweep/root chord
PLAN = {"Rectangular": (1.0, 0.0), "Clipped delta": (0.4, 0.6), "Swept": (0.6, 0.9)}
ROOT_CHORD = 0.050
NOSE_SHELL = (1240, 0.8e-3)              # printed PLA shell, all designs

FACTORS = {
    "Tube material": list(TUBE),
    "Fin material": list(FIN),
    "Nose shape": list(NOSE),
    "Nose length / diameter": [2.0, 3.0, 5.0],
    "Body bore (mm)": [18.4, 21.0, 24.1],
    "Fin count": [3, 4],
    "Fin span (mm)": [20, 30, 40],
    "Fin planform": list(PLAN),
    "Fin edge": list(EDGE),
    "Finish": list(FINISH),
    "Boat-tail": ["None", "25 mm"],
    "Launch guide": ["Lug", "Tower"],
    "Nose ballast (g)": [0, 8, 16],
    "Body extension (mm)": [0, 60, 120],
}
NAMES = list(FACTORS)
BASELINE = {"Tube material": "Kraft paper", "Fin material": "Balsa", "Nose shape": "Ogive",
            "Nose length / diameter": 3.0, "Body bore (mm)": 24.1, "Fin count": 3,
            "Fin span (mm)": 40, "Fin planform": "Clipped delta", "Fin edge": "Square",
            "Finish": "One coat", "Boat-tail": "None", "Launch guide": "Lug",
            "Nose ballast (g)": 0, "Body extension (mm)": 60}


def world(**kw):
    """Default assumptions; override any by name."""
    d = dict(m_rec=0.007, V_rec=22e-6, m_alt=0.008, L_alt=0.040, m_misc=0.0015,
             k_fric=1, k_press=1, k_base=1, margin_min=1.5, v_rail_min=13.0, flutter_sf=1.5,
             rail=1.0, T0=288.15, p0=101325.0, k_imp=1, k_mass=1)
    d.update(kw)
    return np.array([float(d[k]) for k in W])


def to_vector(d):
    p = np.zeros(len(P))
    rt, tw = TUBE[d["Tube material"]]
    rf, tf, G = FIN[d["Fin material"]]
    taper, sw = PLAN[d["Fin planform"]] if isinstance(d["Fin planform"], str) else d["Fin planform"]
    cr = d.get("Root chord (mm)", ROOT_CHORD * 1e3) / 1e3
    ro, pa = FINISH[d["Finish"]]
    vals = dict(di=d["Body bore (mm)"] / 1e3, tw=tw, rho_tube=rt, nose=NOSE[d["Nose shape"]],
                fine=d["Nose length / diameter"], t_nose=NOSE_SHELL[1], rho_nose=NOSE_SHELL[0],
                nfin=d["Fin count"], cr=cr, ct=taper * cr, span=d["Fin span (mm)"] / 1e3,
                sweep=sw * cr, tf_min=tf, rho_fin=rf, G_fin=G, edge=EDGE[d["Fin edge"]],
                rough=ro, paint=pa, boat_d=0.0192 if d["Boat-tail"] != "None" else 0.0,
                boat_L=0.025, lug=1.0 if d["Launch guide"] == "Lug" else 0.0,
                ballast=d["Nose ballast (g)"] / 1e3, ext=d["Body extension (mm)"] / 1e3)
    for k, v in vals.items():
        p[P[k]] = v
    return p


def index_table():
    """Lookup of each factor level's parameter entries, for fast factorial work."""
    base = to_vector(BASELINE)
    tab = []
    for f, lv in FACTORS.items():
        rows = []
        for l in lv:
            v = to_vector({**BASELINE, f: l})
            rows.append(v)
        tab.append(rows)
    return base, tab
