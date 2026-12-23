"""Draws the paper's figures from results/. Usage: python scripts/figures.py"""
import json, pathlib, sys
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from rocketsim import *
from rocketsim.model import fly3dof, simulate
R, FIG = ROOT / "results", ROOT / "figures"; FIG.mkdir(exist_ok=True)
mpl.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
                     "legend.fontsize": 7.5, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300,
                     "legend.frameon": False, "axes.titlelocation": "left", "figure.constrained_layout.use": True})
INK, GREY, BLUE, ORANGE, TEAL = "#222222", "#8A8A8A", "#1F5FA8", "#C8500A", "#1B7F6B"
COL = {"A Card kit": "#8A8A8A", "B All printed": "#7A5BA6", "C Carbon boat-tail": "#1B7F6B", "D Slim fibreglass": "#B8860B",
       "E Stacked winners": BLUE, "F Final": ORANGE}
figs = {}


def letter(ax, s):
    ax.annotate(s, (0, 1), xycoords="axes fraction", xytext=(-34, 8), textcoords="offset points", weight="bold", fontsize=10)


def fig1():
    c = pd.read_csv(R / "crosscheck_component_drag.csv"); s = pd.read_csv(R / "crosscheck_6dof.csv")
    f, ax = plt.subplots(1, 2, figsize=(7.2, 3.1)); lim = (230, 700)
    for a, x, y, t, m, col in ((ax[0], c.apogee_ref, c.apogee_ours, "Component-drag program", "o", BLUE), (ax[1], s.apogee_6dof, s.apogee_ours, "Six-degree-of-freedom program", "s", TEAL)):
        a.plot(lim, lim, color=GREY, lw=.8, zorder=0); a.scatter(x, y, s=22, color=col, marker=m, edgecolor="white", lw=.5)
        a.set(xlim=lim, ylim=lim, xlabel=t + ", peak height (m)", ylabel="This simulator, peak height (m)", xticks=range(300, 701, 100), yticks=range(300, 701, 100)); a.set_aspect("equal")
        a.annotate("equal", (650, 650), xytext=(-4, 6), textcoords="offset points", ha="right", color="#6B6B6B", fontsize=7.5)
    letter(ax[0], "a"); letter(ax[1], "b"); figs["fig1_crosscheck"] = f


def fig2():
    d = pd.read_csv(R / "ofat.csv", keep_default_na=False); b = float(d[d.is_baseline.astype(str) == "True"].apogee.astype(float).iloc[0])
    g = {k: v for k, v in d.groupby("factor", sort=False)}
    rng = {k: (v.apogee.astype(float)[v.feasible.astype(float) > 0].max() - b) for k, v in g.items()}
    names = sorted(g, key=lambda k: rng[k])
    f, ax = plt.subplots(figsize=(7.2, 5.4))
    for i, k in enumerate(names):
        v = g[k]; z = v.apogee.astype(float).values - b; ok = v.feasible.astype(float).values > 0
        ax.plot([z.min(), z.max()], [i, i], color="#DDDDDD", lw=3, zorder=0, solid_capstyle="round")
        ax.scatter(z[ok], np.full(ok.sum(), i), s=26, color=BLUE, zorder=2); ax.scatter(z[~ok], np.full((~ok).sum(), i), s=26, facecolor="white", edgecolor=ORANGE, lw=1.3, zorder=2)
        j = np.where(ok, z, -1e9).argmax(); lev = v.level.astype(str).values[j]
        ax.text(118, i, lev if z[j] > .05 else "baseline is best", va="center", fontsize=7.5)
        if z[j] > .05: ax.text(200, i, f"+{z[j]:.0f} m" if z[j] >= 1 else f"+{z[j]:.1f} m", va="center", ha="right", fontsize=7.5)
    ax.axvline(0, color=INK, lw=.8, zorder=1); ax.set_yticks(range(len(names)), names); ax.set_ylim(-.7, len(names) + .1)
    ax.set_xlim(-32, 202); ax.set_xticks([-25, 0, 25, 50, 75, 100]); ax.set_xlabel(f"Change in peak height from the {b:.0f} m baseline (m)"); ax.xaxis.set_label_coords(.32, -.075)
    ax.spines["bottom"].set_bounds(-32, 108)
    ax.text(118, len(names) - .25, "Best stable level", weight="bold", fontsize=7.5); ax.text(200, len(names) - .25, "Gain", weight="bold", ha="right", fontsize=7.5)
    ax.scatter([], [], s=26, color=BLUE, label="stable"); ax.scatter([], [], s=26, facecolor="white", edgecolor=ORANGE, lw=1.3, label="stability margin below 1.5 diameters")
    f.legend(loc="outside upper left", ncols=2); figs["fig2_one_at_a_time"] = f


def fig3():
    s = pd.read_csv(R / "strategies.csv"); rb = pd.read_csv(R / "random_baselines.csv"); fs = json.loads((R / "factorial_summary.json").read_text())
    f, ax = plt.subplots(1, 2, figsize=(7.2, 3.3), width_ratios=[1, 1.15])
    a = ax[0]; ms = s.motor.unique(); P = s.pivot(index="motor", columns="strategy", values="apogee").loc[ms]; x = np.arange(len(ms))
    for off, k, col, h in ((-.2, "Step by step", TEAL, "///"), (.2, "Joint optimum", ORANGE, "")):
        g = 100 * (P[k] / P["Stacked winners"] - 1); a.bar(x + off, g, .38, color=col, label={"Step by step": "step by step", "Joint optimum": "joint search"}[k], hatch=h, edgecolor="white", lw=0)
        for xi, gi in zip(x + off, g): a.text(xi, gi + .7, f"{gi:.0f}", ha="center", fontsize=7.5)
    lab = {"A8-BP": "A\nblack p.", "B6-BP": "B\nblack p.", "C6-BP": "C\nblack p.", "D10-CP": "D slow\ncomp.", "D21-CP": "D fast\ncomp."}
    a.set_xticks(x, [lab[m] for m in ms]); a.set_ylabel("Extra height over stacking winners (%)"); a.set_xlabel("Motor class"); a.legend(loc="upper left"); a.set_ylim(0, 1.18 * 100 * (P["Joint optimum"] / P["Stacked winners"] - 1).max())
    a = ax[1]; best = fs["best_m"]; bins = np.arange(400, 621, 10)
    ok = rb[rb["stack"] > 0]["stack"]
    a.hist(ok, bins, color=BLUE, alpha=.85, label=f"stacked winners, stable ({len(ok)})"); a.hist(rb["stepwise"], bins, histtype="step", color=TEAL, lw=1.6, label="step by step (1000)")
    a.axvline(best, color=ORANGE, lw=1.4); a.annotate(f"best of 5.6 million:\n{best:.0f} m", (best, 0), xycoords=("data", "axes fraction"), xytext=(-62, 118), textcoords="offset points", ha="right", color=ORANGE, fontsize=7.5)
    a.set_xlabel("Peak height (m)"); a.set_ylabel("Starting designs"); a.legend(loc="upper left"); a.set_xlim(400, 622)
    a.set_ylim(0, a.get_ylim()[1] * 1.05)
    letter(ax[0], "a"); letter(ax[1], "b"); figs["fig3_stacking"] = f


def fig4():
    d = pd.read_csv(R / "sobol.csv").sort_values("total"); m = pd.read_csv(R / "stability_rule.csv")
    f, ax = plt.subplots(1, 2, figsize=(7.2, 3.6), width_ratios=[1.25, 1]); a = ax[0]; y = np.arange(len(d))
    a.barh(y, d.total, xerr=1.96 * d.total_se, color="#F0C9A8", ecolor="#7a4a20", error_kw=dict(lw=.8), label="total, with interactions")
    a.errorbar(d["first"].clip(lower=0), y, xerr=1.96 * d.first_se, fmt="o", ms=4, color=BLUE, lw=.9, label="on its own")
    a.set_yticks(y, d.factor); a.set_xlabel("Share of height variation"); a.legend(loc="lower right"); a.set_xlim(0, .26)
    a = ax[1]; P = m.pivot(index="motor", columns="stability_rule", values="gap_pct").loc[m.motor.unique()]; x = np.arange(len(P))
    for off, k, c, h, n in ((-.2, "on", ORANGE, "", "stability rule on"), (.2, "off", "#6B6B6B", "///", "stability rule off")):
        a.bar(x + off, P[k], .38, color=c, hatch=h, edgecolor="white", lw=0, label=n)
        for xi, gi in zip(x + off, P[k]): a.text(xi, gi + .7, f"{gi:.0f}" if gi >= 2 else f"{gi:.1f}", ha="center", fontsize=7.5)
    a.set_xticks(x, ["A", "B", "C", "D\nslow", "D\nfast"]); a.set_xlabel("Motor class"); a.set_ylabel("Joint search over stacking (% extra)"); a.legend(loc="upper left"); a.set_ylim(0, P.values.max() * 1.25)
    letter(ax[0], "a"); letter(ax[1], "b"); figs["fig4_sensitivity"] = f


def fig5():
    D = json.loads((R / "main_designs.json").read_text()); mot = load_motor("C6-BP"); w = world(); rb = pd.read_csv(R / "robustness.csv")
    f, ax = plt.subplots(1, 2, figsize=(7.2, 3.5), width_ratios=[1.15, 1]); a = ax[0]; names = list(D)
    for n in names:
        d = dict(D[n]); d["Fin planform"] = tuple(d["Fin planform"]) if isinstance(d["Fin planform"], list) else d["Fin planform"]
        p = to_vector(d); z, _, _, tr = fly3dof(p, w, *mot, 0.0, 0.0, 0.005, 0.0, 6000)
        t = np.r_[tr[:, 0], tr[-1, 0]]; h = np.r_[tr[:, 2], z]; a.plot(t, h, color=COL[n], lw=1.8, ls=(0, (4, 2)) if n[0] == "B" else "-")
        a.annotate(f"{n[0]}  {z:.0f} m", (t[-1], z), xytext=(4, -9 if n[0] == "A" else 0), textcoords="offset points", color=COL[n], fontsize=7.5, va="center", weight="bold")
    a.axvspan(0, mot[0][-1, 0], color="#EEEEEE", zorder=0, lw=0); a.text(.93, 690, "motor\nburning", ha="center", va="top", fontsize=7.5, color="#6B6B6B")
    a.set(xlabel="Time after ignition (s)", ylabel="Height (m)", xlim=(0, 12.8), ylim=(0, 710))
    a = ax[1]
    for i, n in enumerate(names):
        v = rb[n + "|apogee"]; q = np.percentile(v, [5, 25, 50, 75, 95]); a.plot(q[[0, 4]], [i, i], color=COL[n], lw=1.6); a.plot(q[[1, 3]], [i, i], color=COL[n], lw=7, solid_capstyle="butt"); a.plot(q[2], i, "o", color="white", ms=3.5)
    a.set_yticks(range(len(names)), names); a.invert_yaxis(); a.set_xlabel("Peak height in 2000 random launches (m)"); a.set_xlim(200, 720)
    letter(ax[0], "a"); letter(ax[1], "b"); figs["fig5_flights"] = f


def main(save=True):
    for g in (fig1, fig2, fig3, fig4, fig5): g()
    if save:
        for k, f in figs.items(): f.savefig(FIG / f"{k}.png", bbox_inches="tight", pad_inches=.05)
    return figs


if __name__ == "__main__":
    main()
