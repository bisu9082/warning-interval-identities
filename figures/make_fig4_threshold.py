#!/usr/bin/env python3
"""Figure 4: the threshold channel and the exact decomposition.

Factorial pipeline only. Designed with minimal in-panel text: panel labels,
axis labels and one short legend per panel. Everything explanatory lives in the
caption, because in-panel prose has not fitted this column width in the
preceding figures.

(a) reach ratio against the tenability threshold
(b) the reported difference over all events and over H, against the threshold
(c) the dilution gap against the reach ratio
(d) the exact decomposition of the reported difference at the primary threshold

Run from the scc directory:
    cd scc && python3 figure_ress/make_fig4_threshold.py
"""
import json, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ressstyle as S
import matplotlib.pyplot as plt

S.setup()
ROOT = Path(__file__).resolve().parent.parent
sw = json.load(open(ROOT / "fed_threshold_sweep.json"))
hb = json.load(open(ROOT / "h_bundle.json"))

assert sw["reproduction_gate_theta_1"]["passed"], "theta=1 gate must pass"

R = sw["rows"]
TH = np.array([r["theta"] for r in R])
WH = np.array([r["w_H"] for r in R])
NH = np.array([r["n_H"] for r in R])
DOM = np.array([r["mean_delta_omega_E1"] for r in R])
DH = np.array([r["mean_delta_H_E1"] for r in R])
GAP = np.array([r["dilution_gap_E1"] for r in R])

vals = {}
fig, axes = plt.subplots(2, 2, figsize=(S.W2, S.W2 * 0.74))
(ax_a, ax_b), (ax_c, ax_d) = axes

# ---------------------------------------------------------------- (a)
ax_a.plot(TH, WH, color=S.TEAL, lw=1.8, marker="o", ms=6,
          markerfacecolor=S.TEAL, markeredgecolor="white", markeredgewidth=0.8)
ax_a.axvline(1.0, color=S.GREY, lw=1.0, ls=(0, (4, 3)))
for t, w, n in zip(TH, WH, NH):
    dx = -11 if t == 1.0 else 0          # clear the dashed marker line
    ax_a.annotate(f"{n}", (t, w), textcoords="offset points", xytext=(dx, 9),
                  ha="center", fontsize=7.4, color=S.GREY)
ax_a.set_xscale("log")
ax_a.set_xticks(TH)
ax_a.set_xticklabels([f"{t:g}" for t in TH], fontsize=8)
ax_a.xaxis.set_minor_locator(plt.NullLocator())
ax_a.set_xlabel("Tenability threshold $\\theta$")
ax_a.set_ylabel("Reach ratio $w_H$")
S.despine(ax_a)
S.headroom(ax_a, 0, 1.0, 1.20, ticks=[0, 0.25, 0.5, 0.75, 1.0])
S.panel_label(ax_a, "a")
vals["a"] = {"theta": TH.tolist(), "w_H": WH.tolist(), "n_H": NH.tolist()}

# ---------------------------------------------------------------- (b)
ax_b.axhline(0, color="black", lw=0.9)
ax_b.plot(TH, DH, color=S.DUSTY_BLUE, lw=1.8, ls=S.LS_CAT4[1], marker="s", ms=5.5,
          markerfacecolor=S.DUSTY_BLUE, markeredgecolor="white",
          markeredgewidth=0.8, label="events in $H$")
ax_b.plot(TH, DOM, color=S.WARM_RED, lw=1.8, ls=S.LS_CAT4[0], marker="^", ms=6,
          markerfacecolor=S.WARM_RED, markeredgecolor="white",
          markeredgewidth=0.8, label="all 160 events")
ax_b.axvline(1.0, color=S.GREY, lw=1.0, ls=(0, (4, 3)))
ax_b.set_xscale("log")
ax_b.set_xticks(TH); ax_b.set_xticklabels([f"{t:g}" for t in TH], fontsize=8)
ax_b.xaxis.set_minor_locator(plt.NullLocator())
ax_b.set_xlabel("Tenability threshold $\\theta$")
ax_b.set_ylabel("Reported difference, $E_1$ (s)")
S.despine(ax_b)
S.headroom(ax_b, -100, 700, 1060, ticks=[-100, 0, 200, 400, 600])
ax_b.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.02), handlelength=2.2,
            labelspacing=0.35)
S.panel_label(ax_b, "b")
vals["b"] = {"theta": TH.tolist(), "delta_omega": DOM.tolist(),
             "delta_H": DH.tolist(),
             "sign_change_omega": [float(DOM[0]), float(DOM[-1])]}

# ---------------------------------------------------------------- (c)
ax_c.scatter(WH, GAP, s=70, marker="o", facecolor=S.AMBER, edgecolor="white",
             linewidth=0.9, zorder=3)
for w, g, t in zip(WH, GAP, TH):
    ax_c.annotate(f"{t:g}", (w, g), textcoords="offset points", xytext=(0, 10),
                  ha="center", fontsize=7.4, color=S.GREY)
ax_c.set_xlabel("Reach ratio $w_H$")
ax_c.set_ylabel("Dilution gap $\\delta(H) - \\delta(\\Omega)$ (s)")
S.despine(ax_c)
S.headroom(ax_c, 0, 760, 1000, ticks=[0, 200, 400, 600, 800])
ax_c.set_xlim(0.05, 1.02)
ax_c.text(0.97, 0.97, f"$r$ = {sw['corr_wH_vs_dilution_gap']:.2f}",
          transform=ax_c.transAxes, ha="right", va="top", fontsize=9)
S.panel_label(ax_c, "c")
vals["c"] = {"w_H": WH.tolist(), "gap": GAP.tolist(),
             "corr": sw["corr_wH_vs_dilution_gap"]}

# ---------------------------------------------------------------- (d)
dec = hb["B2_categories_and_decomposition"]["cells"]
KEYS = ["L_fT_rel", "L_fT_fix", "L_sc_rel", "L_sc_fix",
        "A_fT_rel", "A_fT_fix", "A_sc_rel", "A_sc_fix"]
LAB = ["L/fT/rel", "L/fT/fix", "L/sc/rel", "L/sc/fix",
       "A/fT/rel", "A/fT/fix", "A/sc/rel", "A/sc/fix"]
cH = np.array([dec[k]["decomposition"]["E1"]["contrib_H"] for k in KEYS])
cN = np.array([dec[k]["decomposition"]["E1"]["contrib_notH"] for k in KEYS])
tot = np.array([dec[k]["decomposition"]["E1"]["delta_omega"] for k in KEYS])
y = np.arange(len(KEYS))
ax_d.barh(y, cH, 0.42, color=S.TEAL, edgecolor="white", linewidth=0.7,
          label="$w_H\\,\\delta(H)$")
ax_d.barh(y, cN, 0.42, left=np.where(cH > 0, cH, 0) * 0, color=S.WARM_RED,
          edgecolor="white", linewidth=0.7, hatch="///",
          label="$w_N\\,\\delta(\\Omega \\setminus H)$")
ax_d.scatter(tot, y, s=46, marker="D", facecolor="white", edgecolor="black",
             linewidth=1.1, zorder=5, label="$\\delta(\\Omega)$, their sum")
ax_d.axvline(0, color="black", lw=0.9)
ax_d.set_yticks(y); ax_d.set_yticklabels(LAB, fontsize=7.6)
ax_d.invert_yaxis()
ax_d.set_xlabel("Contribution (s)")
ax_d.spines[["top", "right"]].set_visible(False)
ax_d.set_xlim(-130, 320)
ax_d.legend(loc="lower right", bbox_to_anchor=(1.02, -0.03), handlelength=1.4,
            labelspacing=0.4, fontsize=8)
S.panel_label(ax_d, "d", x=-0.22)
mx = max(abs(dec[k]["decomposition"][e]["recomposition_residual"])
         for k in KEYS for e in ("E1", "E2"))
vals["d"] = {"contrib_H": cH.tolist(), "contrib_notH": cN.tolist(),
             "delta_omega": tot.tolist(), "max_residual": mx,
             "n_notH_negative": int((cN < 0).sum())}

fig.subplots_adjust(hspace=0.52, wspace=0.34)
png = S.save(fig, "Fig4_threshold", outdir=str(ROOT / "figure_ress"))
json.dump(vals, open(ROOT / "figure_ress" / "fig4_values.json", "w"), indent=2)
print("wrote", png)
print(f"  gate passed: {sw['reproduction_gate_theta_1']['passed']}")
print(f"  delta(Omega) sign change: {DOM[0]:+.1f} -> {DOM[-1]:+.1f} s")
print(f"  corr(w_H, gap) = {sw['corr_wH_vs_dilution_gap']}")
print(f"  contrib_notH negative in {vals['d']['n_notH_negative']}/8 cells; "
      f"max decomposition residual {mx}")
