"""Flies the same rockets in two independent open-source programs.

Needs: Java 17+, the OpenRocket 23.09 jar (path as argument 1), and `pip install rocketpy`.
    python crosscheck/compare.py /path/to/OpenRocket-23.09.jar
Writes results/crosscheck_component_drag.csv and results/crosscheck_6dof.csv.
"""
import csv, json, os, pathlib, subprocess, sys, tempfile, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from rocketsim import *
from rocketsim.model import geometry, cd, air, fly1d, simulate

w = world(); MOT = "C6-BP"; mot = load_motor(MOT); tab, info = mot
CASES = {
    "Printed PLA tube": {"Tube material": "Printed PLA"}, "Carbon fins": {"Fin material": "Carbon fibre"},
    "Airfoil fins": {"Fin edge": "Airfoil"}, "Rounded fins": {"Fin edge": "Rounded"}, "Narrow body": {"Body bore (mm)": 18.4},
    "Boat-tail + ballast": {"Boat-tail": "25 mm", "Nose ballast (g)": 12},
    "Swept, polished, tower": {"Fin planform": "Swept", "Finish": "Polished", "Launch guide": "Tower"},
    "Cone nose, 4 fins": {"Nose shape": "Cone", "Fin count": 4},
    "Long von Karman": {"Nose shape": "Von Karman", "Nose length / diameter": 5.0},
    "Narrow, carbon, airfoil": {"Body bore (mm)": 18.4, "Fin material": "Carbon fibre", "Fin edge": "Airfoil", "Finish": "Polished",
                                "Launch guide": "Tower", "Fin span (mm)": 35}}
MAIN = json.loads((ROOT / "results" / "main_designs.json").read_text())
for d in MAIN.values():
    if isinstance(d["Fin planform"], list): d["Fin planform"] = tuple(d["Fin planform"])
ALL = {**{k: {**BASELINE, **v} for k, v in CASES.items()}, **MAIN}


def geo(d):
    p = to_vector(d); o = simulate(p, w, *mot)
    return p, o, geometry(p, w, info[0], info[1], info[3], o[6])


def component_drag(jar):
    tmp = tempfile.mkdtemp(); path = os.path.join(tmp, "cases.csv")
    with open(path, "w", newline="") as fh:
        for n, d in ALL.items():
            p, o, _ = geo(d); csv.writer(fh).writerow([n.replace(",", ";")] + [repr(float(x)) for x in p] + [repr(float(o[6]))])
    pathlib.Path(path + ".motor").write_text("\n".join([" ".join(map(str, info))] + [f"{a} {b}" for a, b in tab[:, :2]]))
    subprocess.run(["javac", "-cp", jar, "-d", tmp, str(ROOT / "crosscheck" / "Run.java")], check=True, capture_output=True)
    out = subprocess.run(["java", "-Djava.awt.headless=true", "-cp", jar + os.pathsep + tmp, "Run", path], capture_output=True, text=True).stdout
    ref = {l.split(",")[1]: [float(x) for x in l.split(",")[2:]] for l in out.splitlines() if l.startswith("RES,")}; rows = []
    for n, d in ALL.items():
        p, o, g = geo(d); r = ref[n.replace(",", ";")]; g2 = g.copy(); g2[5] = g2[2]     # fin friction on body length
        alt = fly1d(g2, w, tab, info[2], info[3], 0.01)[0]
        rows.append(dict(design=n, apogee_ours=o[0], apogee_ref=r[0], diff_pct=100 * (o[0] / r[0] - 1), vmax_ours=o[1], vmax_ref=r[1],
                         cd_ours=o[8], cd_ref=r[2], xcp_ours=o[12], xcp_ref=r[3], xcg_ours=o[11], xcg_ref=r[4], m_ours=o[4], m_ref=r[5],
                         apogee_ours_body_length_friction=alt, diff_alt_pct=100 * (alt / r[0] - 1)))
    return pd.DataFrame(rows)


def six_dof(d):
    from rocketpy import Environment, Rocket, Flight, GenericMotor
    p, o, g = geo(d); rho, T, _ = air(100.0, w); a = np.sqrt(1.4 * 287.053 * T); Ms = np.linspace(.01, .9, 60)
    curve = lambda burn: [[float(m), float(cd(g, w, m * a, burn, rho, T))] for m in Ms]
    env = Environment(latitude=24.4, longitude=54.4, elevation=0); env.set_atmospheric_model(type="custom_atmosphere", wind_u=0.0, wind_v=0.0)
    L, mc, ms = g[2], info[3] - info[2], g[18]
    m = GenericMotor(thrust_source=[[float(t), float(f)] for t, f in tab[:, :2]], burn_time=float(tab[-1, 0]), chamber_radius=info[0] * .45,
                     chamber_height=info[1] * .9, chamber_position=info[1] / 2, propellant_initial_mass=info[2], nozzle_radius=.003, dry_mass=mc,
                     center_of_dry_mass_position=info[1] / 2, dry_inertia=(mc * info[1] ** 2 / 12,) * 2 + (mc * info[0] ** 2 / 8,),
                     coordinate_system_orientation="nozzle_to_combustion_chamber")
    I = ms * L * L / 14
    r = Rocket(radius=g[1] / 2, mass=ms, inertia=(I, I, ms * g[1] ** 2 / 8), power_off_drag=curve(False), power_on_drag=curve(True),
               center_of_mass_without_motor=g[22] / ms, coordinate_system_orientation="nose_to_tail")
    r.add_motor(m, position=L + .005)
    r.add_nose(length=p[4] * g[1], kind={0: "conical", 1: "ogive", 2: "elliptical", 3: "von karman"}[int(p[3])], position=0)
    Lb = p[19] if p[18] > 0 and g[1] > p[18] + 5e-4 else 0
    r.add_trapezoidal_fins(n=int(p[7]), root_chord=p[8], tip_chord=p[9], span=p[10], sweep_length=p[11], position=L - Lb - p[8])
    if Lb: r.add_tail(top_radius=g[1] / 2, bottom_radius=p[18] / 2, length=Lb, position=L - Lb)
    f = Flight(rocket=r, environment=env, rail_length=1.0, inclination=90, heading=90, terminate_on_apogee=True, max_time_step=.02)
    return o[0], f.apogee, o[3], r.static_margin(0)


if __name__ == "__main__":
    R = ROOT / "results"; c = component_drag(sys.argv[1]); c.to_csv(R / "crosscheck_component_drag.csv", index=False)
    print(c[["design", "apogee_ours", "apogee_ref", "diff_pct", "diff_alt_pct"]].round(2).to_string(index=False))
    s = pd.DataFrame([(n, *six_dof(d)) for n, d in MAIN.items()], columns="design apogee_ours apogee_6dof margin_ours margin_6dof".split())
    s.insert(3, "diff_pct", 100 * (s.apogee_ours / s.apogee_6dof - 1)); s.to_csv(R / "crosscheck_6dof.csv", index=False); print(s.round(3).to_string(index=False))
