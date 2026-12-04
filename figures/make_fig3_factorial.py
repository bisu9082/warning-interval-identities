#!/usr/bin/env python3
"""Figure 3: the factorial, the measurement-scope channel, and alert outcomes.

Every panel uses the factorial pipeline, with 23 temporal descriptors and 200
trees, and none is pooled with the composite values of Figure 2.

(a) 32 reported differences over all events
(b) the same 32 restricted to events that reach the threshold
(c) main effects of the three protocol choices, by estimator
(d) size-matched control: the span under 2000 random subsets of size |H|
(e) alert outcomes in four categories, not three

Run from the scc directory:
    cd scc && python3 figure_ress/make_fig3_factorial.py
"""
import json, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ressstyle as S
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.gridspec import GridSpec

S.setup()
ROOT = Path(__file__).resolve().parent.parent
LEAK = ROOT.parent / "firenose2" / "leakage"

hr = json.load(open(ROOT / "h_restricted.json"))
hb = json.load(open(ROOT / "h_bundle.json"))
SM = json.load(open(LEAK / "SUMMARY.json"))

assert hr["reproduction_passed"], "Omega column must reproduce the deposited factorial"

KEYS = ["L_fT_rel", "L_fT_fix", "L_sc_rel", "L_sc_fix",
        "A_fT_rel", "A_fT_fix", "A_sc_rel", "A_sc_fix"]
ROWLAB = ["L/fT/rel", "L/fT/fix", "L/sc/rel", "L/sc/fix",
          "A/fT/rel", "A/fT/fix", "A/sc/rel", "A/sc/fix"]
ESTS = ["E1", "E2", "E3", "E4"]

# diverging map built from the earth palette, cream at zero
CMAP = LinearSegmentedColormap.from_list(
    "earth_div", [S.ROSE, S.WARM_RED, S.CREAM, S.TEAL, S.DARK_TEAL])

vals = {}
fig = plt.figure(figsize=(S.W2, S.W2 * 0.92))
gs = GridSpec(2, 6, figure=fig, height_ratios=[1.0, 0.82],
              hspace=0.58, wspace=1.15)
ax_a = fig.add_subplot(gs[0, 0:2])
ax_b = fig.add_subplot(gs[0, 2:4])
ax_c = fig.add_subplot(gs[0, 4:6])
ax_d = fig.add_subplot(gs[1, 0:3])
ax_e = fig.add_subplot(gs[1, 3:6])

# ------------------------------------------------- (a) and (b) heatmaps
M = {sc: np.array([[hr["cells"][k][sc][e]["delta"] for e in ESTS] for k in KEYS])
     for sc in ("omega", "H")}
lim = max(abs(M["omega"]).max(), abs(M["H"]).max())
norm = TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim)
for ax, sc, lab, ttl in ((ax_a, "omega", "a", "all events ($n$ = 160)"),
                         (ax_b, "H", "b", "events in $H$ ($n$ = 74)")):
    im = ax.imshow(M[sc], cmap=CMAP, norm=norm, aspect="auto")
    ax.set_xticks(range(4))
    ax.set_xticklabels(["$E_1$", "$E_2$", "$E_3$", "$E_4$"])
    ax.set_yticks(range(8))
    ax.set_yticklabels(ROWLAB if lab == "a" else [""] * 8, fontsize=7.6)
    for i in range(8):
        for j in range(4):
            v = M[sc][i, j]
            ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=7.0,
                    color="white" if abs(v) > lim * 0.52 else "black")
    ax.set_xlabel("Estimator")
    if lab == "a":
        ax.set_ylabel("Configuration (C1/C2/C3)")
    ax.set_title(ttl, fontsize=8.6, pad=5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    S.panel_label(ax, lab, x=-0.30 if lab == "a" else -0.16, y=1.14)
vals["ab"] = {"omega": M["omega"].tolist(), "H": M["H"].tolist(),
              "span_omega": hr["summary_omega"]["span"],
              "span_H": hr["summary_H"]["span"]}

# ------------------------------------------------- (c) main effects
me = SM["F3_main_effects_on_delta"]
chans = ["resample", "feature", "grid"]
cname = ["C1 resampling", "C2 feature axis", "C3 schedule"]
x = np.arange(4); w = 0.26
for i, (ch, nm) in enumerate(zip(chans, cname)):
    v = [me[f"{e}_{suf}"][ch] for e, suf in
         (("E1", "unclipped"), ("E2", "clipped"), ("E3", "cond_mean"), ("E4", "cond_median"))]
    ax_c.bar(x + (i - 1) * w, v, w, color=S.C_CAT4[i], edgecolor="white",
             linewidth=0.6, hatch=S.HATCH_CAT4[i], label=nm)
ax_c.axhline(0, color="black", lw=0.8)
ax_c.set_xticks(x); ax_c.set_xticklabels(["$E_1$", "$E_2$", "$E_3$", "$E_4$"])
ax_c.set_ylabel("Main effect (s)")
ax_c.set_xlabel("Estimator")
S.despine(ax_c)
S.headroom(ax_c, -80, 150, 330, ticks=[-50, 0, 50, 100, 150])
ax_c.legend(loc="upper left", bbox_to_anchor=(-0.03, 1.03), handlelength=1.3,
            labelspacing=0.3, handletextpad=0.5)
S.panel_label(ax_c, "c", x=-0.30, y=1.14)
vals["c"] = {e: {ch: me[f"{e}_{suf}"][ch] for ch in chans}
             for e, suf in (("E1", "unclipped"), ("E2", "clipped"),
                            ("E3", "cond_mean"), ("E4", "cond_median"))}

# ------------------------------------------------- (d) size-matched control
c = hb["B1_control"]; r = c["random_subsets"]
rng = np.random.default_rng(3)
# the deposited summary gives mean, sd and the 95% range; we draw the reference
# curve from those moments rather than storing 2000 values
xs = np.linspace(150, 900, 400)
pdf = np.exp(-0.5 * ((xs - r["span_mean"]) / r["span_sd"]) ** 2)
ax_d.fill_between(xs, pdf, color=S.DUSTY_BLUE, alpha=0.30, lw=0)
ax_d.plot(xs, pdf, color=S.DUSTY_BLUE, lw=1.6)
for q, lab in ((r["span_ci95"][0], None), (r["span_ci95"][1], None)):
    ax_d.axvline(q, color=S.DUSTY_BLUE, lw=1.0, ls=(0, (2, 2)))
ax_d.axvline(c["omega"]["span"], color=S.AMBER, lw=2.0,
             label=f"all 160 events: {c['omega']['span']:.0f} s")
ax_d.axvline(c["H"]["span"], color=S.WARM_RED, lw=2.0,
             label=f"$H$, 74 events: {c['H']['span']:.0f} s")
ax_d.plot([r["span_max"]], [0.035], marker="v", ms=6, color=S.DUSTY_BLUE,
          clip_on=False)
ax_d.set_xlabel("Span of the 32 reported differences (s)")
ax_d.set_ylabel("Random subsets\nof size 74")
ax_d.set_yticks([])
ax_d.spines[["top", "right", "left"]].set_visible(False)
ax_d.set_xlim(150, 920)
ax_d.set_ylim(0, 1.78)
ax_d.text(r["span_mean"], 0.98,
          f"2000 random subsets\nmean {r['span_mean']:.0f} s, sd {r['span_sd']:.0f} s\n"
          f"95% [{r['span_ci95'][0]:.0f}, {r['span_ci95'][1]:.0f}] s",
          ha="center", va="bottom", fontsize=8, linespacing=1.45)
ax_d.text(r["span_max"], 0.10, f"largest\n{r['span_max']:.0f} s", ha="center",
          va="bottom", fontsize=7.6, color=S.DUSTY_BLUE, linespacing=1.3)
ax_d.legend(loc="upper right", bbox_to_anchor=(1.03, 1.03), handlelength=1.3,
            labelspacing=0.35, fontsize=8)
ax_d.text(0.5, -0.40,
          f"subsets reaching the span of $H$: {r['n_span_ge_H']} of {c['B']}",
          transform=ax_d.transAxes, ha="center", va="top", fontsize=8.2)
S.panel_label(ax_d, "d", x=-0.11)
vals["d"] = {"omega_span": c["omega"]["span"], "H_span": c["H"]["span"],
             "random": r}

# ------------------------------------------------- (e) four-way categories
cat = hb["B2_categories_and_decomposition"]["cells"]["A_sc_fix"]["categories"]
order = ["before_hazard_in_H", "late_in_H", "alarm_on_event_without_hazard", "silent"]
labs = ["before the reference\n(in $H$)", "after the reference\n(late)",
        "on an event with no\nreference at all", "no alarm"]
yb = np.arange(2)
left = np.zeros(2)
for i, (k, lb) in enumerate(zip(order, labs)):
    v = np.array([cat["dynamic"][k], cat["static"][k]])
    ax_e.barh(yb, v, 0.55, left=left, color=S.C_CAT4[i], edgecolor="white",
              linewidth=0.8, hatch=S.HATCH_CAT4[i], label=lb)
    for j in range(2):
        if v[j] > 0.055:
            ax_e.text(left[j] + v[j] / 2, yb[j], f"{v[j]:.3f}", ha="center",
                      va="center", fontsize=7.8,
                      color="white" if i in (0, 1) else "black")
    left += v
ax_e.set_yticks(yb); ax_e.set_yticklabels(["temporal", "static"])
ax_e.set_xlabel("Fraction of the 160 events")
ax_e.set_xlim(0, 1.0)
ax_e.spines[["top", "right", "left"]].set_visible(False)
ax_e.tick_params(axis="y", length=0)
ax_e.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.30), ncol=2,
            handlelength=1.4, labelspacing=0.5, columnspacing=1.2,
            handletextpad=0.6)
S.panel_label(ax_e, "e", x=-0.14)
vals["e"] = {disp: {k: cat[m][k] for k in order}
             for m, disp in (("dynamic", "temporal"), ("static", "static"))}

png = S.save(fig, "Fig3_factorial", outdir=str(ROOT / "figure_ress"))
json.dump(vals, open(ROOT / "figure_ress" / "fig3_values.json", "w"), indent=2)
print("wrote", png)
print(f"  span omega {vals['ab']['span_omega']}  H {vals['ab']['span_H']}")
print(f"  control: {r['n_span_ge_H']}/{c['B']} subsets reach the H span, max {r['span_max']}")
for m in ("temporal", "static"):
    print(f"  {m}: " + "  ".join(f"{k.split('_')[0]}={vals['e'][m][k]:.4f}" for k in order))
