#!/usr/bin/env python3
"""Figure 1: the corpus, the reference it supplies, and the reach ratio.

(a) duration distribution, establishing the heavy tail (D1)
(b) reference time against duration, which shows the substitution directly:
    the 86 events that never cross the threshold lie exactly on t_haz = T
(c) failure to warn by duration quintile, establishing length-biased failure (D2)
(d) reach ratio across the three benchmarks

Run from the scc directory:
    cd scc && python3 figure_ress/make_fig1_corpus.py
"""
import json, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ressstyle as S
import matplotlib.pyplot as plt

S.setup()
ROOT = Path(__file__).resolve().parent.parent          # scc/
LEAK = ROOT.parent / "firenose2" / "leakage"

z = np.load(LEAK / "abs_arrays.npz", allow_pickle=True)
T = z["dur"].astype(float)
HAZ = z["t_haz"].astype(float)
R = z["fed_reached"].astype(bool)
fr = json.load(open(ROOT / "fire_reference.json"))
hb = json.load(open(ROOT / "h_bundle.json"))

vals = {}
fig, axes = plt.subplots(2, 2, figsize=(S.W2, S.W2 * 0.68))
(ax_a, ax_b), (ax_c, ax_d) = axes

# ---------------------------------------------------------------- (a)
bins = np.logspace(np.log10(T.min()), np.log10(T.max()), 22)
ax_a.hist(T, bins=bins, color=S.TEAL, edgecolor="white", linewidth=0.6)
ax_a.set_xscale("log")
ax_a.set_xlabel("Event duration $T$ (s)")
ax_a.set_ylabel("Events")
S.despine(ax_a)
ax_a.xaxis.set_minor_locator(plt.NullLocator())
ax_a.set_xticks([300, 1000, 3000, 10000])
ax_a.set_xticklabels(["300", "1000", "3000", "10000"])
h_max = np.histogram(T, bins=bins)[0].max()
S.headroom(ax_a, 0, h_max, h_max * 1.42, ticks=np.arange(0, h_max + 1, 10))
sd_log = fr["D1"]["sd_log_scale"]
ax_a.text(0.97, 0.95,
          f"$n$ = {len(T)}\n{T.min():.0f} to {T.max():.0f} s\n"
          f"sd of $\\log T$ = {sd_log:.2f}",
          transform=ax_a.transAxes, ha="right", va="top", linespacing=1.5)
S.panel_label(ax_a, "a")
vals["a"] = {"n": int(len(T)), "T_min": float(T.min()), "T_max": float(T.max()),
             "sd_log_T": round(float(sd_log), 4)}

# ---------------------------------------------------------------- (b)
ax_b.plot([T.min() * 0.8, T.max() * 1.2], [T.min() * 0.8, T.max() * 1.2],
          color=S.GREY, lw=1.0, ls=(0, (4, 3)), zorder=1)
ax_b.scatter(T[R], HAZ[R], s=26, marker=S.MK_TEMPORAL, facecolor=S.TEAL,
             edgecolor="white", linewidth=0.5, zorder=3,
             label=f"reached ($n$ = {int(R.sum())})")
ax_b.scatter(T[~R], HAZ[~R], s=30, marker=S.MK_STATIC, facecolor=S.WARM_RED,
             edgecolor="white", linewidth=0.5, zorder=4,
             label=f"not reached ($n$ = {int((~R).sum())})")
ax_b.set_xscale("log"); ax_b.set_yscale("log")
ax_b.set_xlabel("Event duration $T$ (s)")
ax_b.set_ylabel("Reference time $t_{\\mathrm{haz}}$ (s)")
ax_b.set_xlim(T.min() * 0.75, T.max() * 1.9)
ax_b.set_ylim(HAZ.min() * 0.62, T.max() * 2.0)
ax_b.set_xticks([300, 1000, 3000, 10000]); ax_b.set_xticklabels(["300", "1000", "3000", "10000"])
ax_b.set_yticks([300, 1000, 3000, 10000]); ax_b.set_yticklabels(["300", "1000", "3000", "10000"])
ax_b.xaxis.set_minor_locator(plt.NullLocator())
ax_b.yaxis.set_minor_locator(plt.NullLocator())
ax_b.spines["left"].set_bounds(HAZ.min() * 0.62, T.max() * 1.05)
ax_b.spines["bottom"].set_bounds(T.min() * 0.75, T.max() * 1.2)
S.despine(ax_b)
ax_b.legend(loc="lower right", bbox_to_anchor=(1.0, -0.02), handletextpad=0.4,
            labelspacing=0.35)
ax_b.text(0.03, 0.97,
          "units off the diagonal have a\nmeasured crossing; units on it\n"
          "carry $t_{\\mathrm{haz}} = T$ by substitution",
          transform=ax_b.transAxes, ha="left", va="top", fontsize=8,
          linespacing=1.4)
S.panel_label(ax_b, "b")
on_diag = int(np.isclose(HAZ[~R], T[~R]).sum())
vals["b"] = {"n_reached": int(R.sum()), "n_not_reached": int((~R).sum()),
             "non_reaching_on_diagonal": on_diag}

# ---------------------------------------------------------------- (c)
qt = [b["scale_median"] for b in fr["D2_temporal"]["bins"]]
ft = [b["fail_rate"] for b in fr["D2_temporal"]["bins"]]
fs = [b["fail_rate"] for b in fr["D2_static"]["bins"]]
x = np.arange(len(qt))
w = 0.38
ax_c.bar(x - w / 2, ft, w, color=S.C_TEMPORAL, edgecolor="white", linewidth=0.6,
         label="temporal")
ax_c.bar(x + w / 2, fs, w, color=S.C_STATIC, edgecolor="white", linewidth=0.6,
         hatch="///", label="static")
ax_c.set_xticks(x)
ax_c.set_xticklabels([f"{v:.0f}" for v in qt])
ax_c.set_xlabel("Duration quintile, median $T$ (s)")
ax_c.set_ylabel("Fails to warn before $t_{\\mathrm{haz}}$")
S.despine(ax_c)
S.headroom(ax_c, 0, 1.0, 1.30, ticks=[0, 0.25, 0.5, 0.75, 1.0])
rt = fr["D2_temporal"]["corr_logscale_fail"]
rs = fr["D2_static"]["corr_logscale_fail"]
ax_c.text(0.02, 0.97,
          f"$r(\\log T,\\ \\mathrm{{fail}})$\ntemporal {rt['r']:.2f} ($p$ = {rt['p']:.3f})\n"
          f"static {rs['r']:.2f} ($p$ < 0.001)",
          transform=ax_c.transAxes, ha="left", va="top", linespacing=1.5)
ax_c.legend(loc="upper right", ncol=2, handlelength=1.4, columnspacing=1.0)
S.panel_label(ax_c, "c")
vals["c"] = {"quintile_median_T": qt, "fail_rate_temporal": ft,
             "fail_rate_static": fs,
             "corr_temporal": rt, "corr_static": rs}

# ---------------------------------------------------------------- (d)
rows = hb["B3_reach_ratio"]["rows"]
names = ["NIST FCD", "C-MAPSS", "PhysioNet"]
# How each benchmark treats units without a reference is explained in the
# caption rather than in the panel: the three notes do not fit side by side at
# this width without colliding, and shrinking them to fit would make them
# unreadable in print.
ratios = [r["ratio_H_over_omega"] for r in rows]
cnt = [f"{r['n_H']}/{r['n_omega']}" for r in rows]
cols = [S.TEAL, S.AMBER, S.DUSTY_BLUE]
hats = ["", "...", "xxx"]
xb = np.arange(3)
ax_d.bar(xb, ratios, 0.58, color=cols, edgecolor="white", linewidth=0.8)
for b, h in zip(ax_d.patches, hats):
    b.set_hatch(h)
for i, (v, c) in enumerate(zip(ratios, cnt)):
    ax_d.text(i, v + 0.04, f"{v:.3f}\n({c})", ha="center", va="bottom",
              fontsize=8.5, linespacing=1.3)
ax_d.set_xticks(xb); ax_d.set_xticklabels(names)
ax_d.set_xlim(-0.62, 2.62)
ax_d.set_ylabel("Reach ratio $w_H = |H| / |\\Omega|$")
S.despine(ax_d)
S.headroom(ax_d, 0, 1.0, 1.42, ticks=[0, 0.25, 0.5, 0.75, 1.0])
ax_d.spines["bottom"].set_bounds(-0.45, 2.45)
S.panel_label(ax_d, "d")
vals["d"] = {"benchmarks": [r["benchmark"] for r in rows], "ratios": ratios,
             "counts": cnt}

fig.subplots_adjust(hspace=0.46, wspace=0.30)
png = S.save(fig, "Fig1_corpus", outdir=str(ROOT / "figure_ress"))
json.dump(vals, open(ROOT / "figure_ress" / "fig1_values.json", "w"), indent=2)
print("wrote", png)
for k, v in vals.items():
    print(f"  ({k})", json.dumps(v)[:150])
