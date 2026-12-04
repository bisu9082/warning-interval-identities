#!/usr/bin/env python3
"""Figure 5: simulation with a known answer.

Minimal in-panel text by design; explanation lives in the caption.

(a) the four estimators and the oracle as dispersion grows, true advantage zero
(b) the unclipped mean under three strengths of length coupling
(c) reported against true advantage, showing the error changing sign
(d) the identity of Eq. (bias) checked against measurement across every
    simulated point

Run from the scc directory:
    cd scc && python3 figure_ress/make_fig5_simulation.py
"""
import json, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ressstyle as S
import matplotlib.pyplot as plt

S.setup()
ROOT = Path(__file__).resolve().parent.parent
LEAK = ROOT.parent / "firenose2" / "leakage"
mo = json.load(open(LEAK / "montecarlo_oracle.json"))
m2 = json.load(open(LEAK / "montecarlo2.json"))

vals = {}
fig, axes = plt.subplots(2, 2, figsize=(S.W2, S.W2 * 0.72))
(ax_a, ax_b), (ax_c, ax_d) = axes

# ---------------------------------------------------------------- (a)
sw = mo["sigma_sweep_oracle"]
sg = np.array([r["sigma"] for r in sw])
series = [("$E_1$", [r["E1"] for r in sw], S.WARM_RED, S.LS_CAT4[0], S.MK_CAT4[0]),
          ("$E_2$", [r["E2"] for r in sw], S.AMBER, S.LS_CAT4[1], S.MK_CAT4[1]),
          ("$E_3$", [r["E3"] for r in sw], S.TEAL, S.LS_CAT4[2], S.MK_CAT4[2]),
          ("$E_4$", [r["E4"] for r in sw], S.DUSTY_BLUE, S.LS_CAT4[3], S.MK_CAT4[3])]
ax_a.axhline(0, color="black", lw=0.9)
for nm, v, c, ls, mk in series:
    ax_a.plot(sg, v, color=c, ls=ls, lw=1.7, marker=mk, ms=5,
              markerfacecolor=c, markeredgecolor="white", markeredgewidth=0.7,
              label=nm)
ax_a.plot(sg, [r["orc"] for r in sw], color="black", lw=1.4, ls=(0, (1, 1.4)),
          marker="*", ms=8, label="oracle")
ax_a.axvline(m2["sigma_real"], color=S.GREY, lw=1.0, ls=(0, (4, 3)))
ax_a.set_xlabel("Dispersion $\\sigma$ of $\\log T$")
ax_a.set_ylabel("Reported advantage (s)")
S.despine(ax_a)
S.headroom(ax_a, -20, 190, 320, ticks=[0, 50, 100, 150])
ax_a.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.03), ncol=3,
            handlelength=2.0, columnspacing=1.0, labelspacing=0.3)
S.panel_label(ax_a, "a")
vals["a"] = {"sigma": sg.tolist(),
             **{k: [r[k] for r in sw] for k in ("orc", "E1", "E2", "E3", "E4")}}

# ---------------------------------------------------------------- (b)
for i, g in enumerate(("gamma0.0", "gamma1.0", "gamma2.0")):
    rows = m2["sweeps"][g]
    xs = [r["sigma"] for r in rows]
    ys = [r["d_E1"] for r in rows]
    ax_b.plot(xs, ys, color=S.C_CAT4[i], ls=S.LS_CAT4[i], lw=1.8,
              marker=S.MK_CAT4[i], ms=5, markerfacecolor=S.C_CAT4[i],
              markeredgecolor="white", markeredgewidth=0.7,
              label=f"$\\gamma$ = {g.replace('gamma','')}")
ax_b.axhline(0, color="black", lw=0.9)
ax_b.axvline(m2["sigma_real"], color=S.GREY, lw=1.0, ls=(0, (4, 3)))
ax_b.set_xlabel("Dispersion $\\sigma$ of $\\log T$")
ax_b.set_ylabel("$E_1$ reported advantage (s)")
S.despine(ax_b)
S.headroom(ax_b, -20, 190, 300, ticks=[0, 50, 100, 150])
ax_b.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.03), ncol=3,
            handlelength=2.0, columnspacing=1.0)
S.panel_label(ax_b, "b")
vals["b"] = {g: [{"sigma": r["sigma"], "d_E1": round(r["d_E1"], 1)}
                 for r in m2["sweeps"][g]]
             for g in ("gamma0.0", "gamma1.0", "gamma2.0")}

# ---------------------------------------------------------------- (c)
oc = mo["oracle_checks"]
cases = ["true_zero", "true_small", "true_large"]
orc = np.array([oc[c]["orc"] for c in cases])
x = np.arange(3); w = 0.2
for i, (e, c_, h) in enumerate((("E1", S.WARM_RED, ""), ("E2", S.AMBER, "///"),
                                ("E3", S.TEAL, "..."), ("E4", S.DUSTY_BLUE, "xxx"))):
    v = [oc[c][e] for c in cases]
    ax_c.bar(x + (i - 1.5) * w, v, w, color=c_, edgecolor="white", linewidth=0.6,
             hatch=h, label=f"${e[0]}_{e[1]}$")
ax_c.scatter(x, orc, s=70, marker="D", facecolor="white", edgecolor="black",
             linewidth=1.2, zorder=6, label="oracle")
ax_c.axhline(0, color="black", lw=0.9)
ax_c.set_xticks(x)
ax_c.set_xticklabels([f"{v:.1f}" for v in orc])
ax_c.set_xlabel("True advantage (s)")
ax_c.set_ylabel("Reported advantage (s)")
S.despine(ax_c)
S.headroom(ax_c, -10, 180, 300, ticks=[0, 50, 100, 150])
ax_c.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.03), ncol=3,
            handlelength=1.3, columnspacing=0.9)
S.panel_label(ax_c, "c")
vals["c"] = {c: oc[c] for c in cases}

# ---------------------------------------------------------------- (d)
meas, pred = [], []
for g in ("gamma0.0", "gamma1.0", "gamma2.0"):
    for r in m2["sweeps"][g]:
        meas.append(r["d_E1"] - r["d_E2"])
        pred.append(r["bias_formula"])
meas, pred = np.array(meas), np.array(pred)
lim = [min(meas.min(), pred.min()) - 8, max(meas.max(), pred.max()) + 8]
ax_d.plot(lim, lim, color=S.GREY, lw=1.1, ls=(0, (4, 3)), zorder=1)
ax_d.scatter(pred, meas, s=46, marker="o", facecolor=S.TEAL, edgecolor="white",
             linewidth=0.7, zorder=3)
ax_d.set_xlabel("$q_A\\bar{o}_A - q_B\\bar{o}_B$ (s)")
ax_d.set_ylabel("Measured $\\Delta E_1 - \\Delta E_2$ (s)")
ax_d.set_xlim(lim); ax_d.set_ylim(lim)
S.despine(ax_d)
mx = float(np.max(np.abs(meas - pred)))
ax_d.text(0.97, 0.06, f"max $|$error$|$ = {mx:.1f} s\n$n$ = {len(meas)} points",
          transform=ax_d.transAxes, ha="right", va="bottom", fontsize=8.2,
          linespacing=1.45)
S.panel_label(ax_d, "d")
vals["d"] = {"n_points": len(meas), "max_abs_error_s": round(mx, 2),
             "measured": [round(v, 2) for v in meas.tolist()],
             "predicted": [round(v, 2) for v in pred.tolist()]}

fig.subplots_adjust(hspace=0.50, wspace=0.34)
png = S.save(fig, "Fig5_simulation", outdir=str(ROOT / "figure_ress"))
json.dump(vals, open(ROOT / "figure_ress" / "fig5_values.json", "w"), indent=2)
print("wrote", png)
print(f"  sigma sweep: E1 {sw[0]['E1']} -> {sw[-1]['E1']} s,  oracle {sw[0]['orc']} -> {sw[-1]['orc']} s")
print(f"  oracle checks: " + ", ".join(f"{oc[c]['orc']}->E1 {oc[c]['E1']}" for c in cases))
print(f"  identity in simulation: {len(meas)} points, max |error| {mx:.1f} s")
