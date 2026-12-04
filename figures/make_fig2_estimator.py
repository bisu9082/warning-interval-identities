#!/usr/bin/env python3
"""Figure 2: the estimator channel, in the composite configuration only.

Every panel uses the composite (legacy) pipeline of Methods, never the
factorial. The two are not pooled anywhere in this figure.

(a) the reported advantage across ten split and model seeds
(b) the four per-method summaries, showing where the 177.4 s gap comes from
(c) per-event signed intervals, showing the negative tail the gap rides on
(d) overshoot of each late alarm against the duration of its event, which is
    why the two factors of the identity grow together

Run from the scc directory:
    cd scc && python3 figure_ress/make_fig2_estimator.py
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

ss = json.load(open(LEAK / "seed_sweep.json"))
ic = json.load(open(LEAK / "identity_check.json"))
z = np.load(LEAK / "legacy_probe.npz")
LS, LD = z["ls"], z["ld"]
DUR = np.load(ROOT.parent / "firenose2" / "Step4" / "dur.npy")

# the deposited identity must be reproduced by these arrays before plotting
assert abs((LD.mean() - LS.mean()) - ic["E1_unclipped"]["delta"]) < 1e-3
assert abs(int((LS < 0).sum()) - ic["late_alarms"]["static"]["n"]) < 1e-9

vals = {}
fig, axes = plt.subplots(2, 2, figsize=(S.W2, S.W2 * 0.70))
(ax_a, ax_b), (ax_c, ax_d) = axes

# ---------------------------------------------------------------- (a)
seeds = [r["seed"] for r in ss["per_seed"]]
dels = [r["delta"] for r in ss["per_seed"]]
ps = [r["p"] for r in ss["per_seed"]]
sig = [p < 0.05 for p in ps]
cols = [S.WARM_RED if s else S.DUSTY_BLUE for s in sig]
ax_a.axhspan(ss["delta_mean"] - ss["delta_sd"], ss["delta_mean"] + ss["delta_sd"],
             color=S.CREAM, zorder=0)
ax_a.axhline(ss["delta_mean"], color=S.GREY, lw=1.1, ls=(0, (5, 2)), zorder=1)
ax_a.bar(seeds, dels, 0.62, color=cols, edgecolor="white", linewidth=0.7, zorder=2)
for i, s in enumerate(sig):
    if s:
        ax_a.text(seeds[i], dels[i] + 8, "*", ha="center", va="bottom",
                  fontsize=12, color=S.WARM_RED)
ax_a.set_xticks(seeds)
ax_a.set_xlabel("Split and model seed")
ax_a.set_ylabel("Reported advantage (s)")
S.despine(ax_a)
S.headroom(ax_a, 0, 320, 640, ticks=[0, 100, 200, 300])
ax_a.text(0.02, 0.97,
          f"mean {ss['delta_mean']} s, sd {ss['delta_sd']} s\n"
          f"range {ss['delta_min']} to {ss['delta_max']} s\n"
          f"* $p$ < 0.05, in {ss['seeds_p_below_05']} of {ss['n_seeds']} seeds\n"
          f"seed 0 is the one that was published",
          transform=ax_a.transAxes, ha="left", va="top", linespacing=1.5)
S.panel_label(ax_a, "a")
vals["a"] = {"seeds": seeds, "deltas": dels, "p": ps,
             "mean": ss["delta_mean"], "sd": ss["delta_sd"],
             "n_sig": ss["seeds_p_below_05"]}

# ---------------------------------------------------------------- (b)
e1 = [ic["E1_unclipped"]["static"], ic["E1_unclipped"]["dynamic"]]
e2 = [ic["E2_clipped"]["static"], ic["E2_clipped"]["dynamic"]]
x = np.arange(2); w = 0.36
ax_b.bar(x - w / 2, e1, w, color=S.TEAL, edgecolor="white", linewidth=0.7,
         )
ax_b.bar(x + w / 2, e2, w, color=S.AMBER, edgecolor="white", linewidth=0.7,
         hatch="///")
# bars are labelled directly; a legend does not fit this panel width without
# covering the values (rule R-10)
for xi, v in zip(x - w / 2, e1):
    ax_b.text(xi, v + 14, f"$E_1$\n{v:.1f}", ha="center", va="bottom",
              fontsize=8.5, linespacing=1.3)
for xi, v in zip(x + w / 2, e2):
    ax_b.text(xi, v + 14, f"$E_2$\n{v:.1f}", ha="center", va="bottom",
              fontsize=8.5, linespacing=1.3)
ax_b.set_xticks(x); ax_b.set_xticklabels(["static", "temporal"])
ax_b.set_ylabel("Mean reported interval (s)")
S.despine(ax_b)
S.headroom(ax_b, 0, 460, 1020, ticks=[0, 150, 300, 450])
d1 = ic["E1_unclipped"]["delta"]; d2 = ic["E2_clipped"]["delta"]
gap = ic["delta_E1_minus_delta_E2"]; res = ic["residual_s"]
ax_b.text(0.5, 0.995,
          f"$\\Delta E_1$ = {d1:.1f} s    $\\Delta E_2$ = {d2:.1f} s\n"
          f"$\\Delta E_1 - \\Delta E_2$ = {gap:.1f} s\n"
          f"$q_A\\bar{{o}}_A - q_B\\bar{{o}}_B$ = "
          f"{ic['identity_rhs_q_times_overshoot']:.1f} s\n"
          f"residual = {res:.1e} s",
          transform=ax_b.transAxes, ha="center", va="top", linespacing=1.6)
S.panel_label(ax_b, "b")
vals["b"] = {"E1": e1, "E2": e2, "dE1": d1, "dE2": d2, "gap": gap,
             "rhs": ic["identity_rhs_q_times_overshoot"], "residual": res}

# ---------------------------------------------------------------- (c)
bins = np.linspace(-9600, 3600, 34)
ax_c.hist(LS, bins=bins, color=S.WARM_RED, alpha=0.85, edgecolor="white",
          linewidth=0.5, label="static")
ax_c.hist(LD, bins=bins, color=S.TEAL, alpha=0.72, edgecolor="white",
          linewidth=0.5, label="temporal")
ax_c.axvline(0, color=S.GREY, lw=1.1, ls=(0, (4, 3)))
ax_c.set_xlabel("Signed interval $\\ell_i = t_{\\mathrm{haz}} - t_{\\mathrm{call}}$ (s)")
ax_c.set_ylabel("Events")
S.despine(ax_c)
cnt = np.histogram(LS, bins=bins)[0].max()
S.headroom(ax_c, 0, cnt, cnt * 1.55, ticks=np.arange(0, cnt + 1, 25))
ax_c.text(0.02, 0.97,
          f"late alarms:  static {int((LS<0).sum())},  temporal {int((LD<0).sum())}",
          transform=ax_c.transAxes, ha="left", va="top", fontsize=8.2,
          linespacing=1.5)
ax_c.legend(loc="upper left", bbox_to_anchor=(0.02, 0.84), handlelength=1.3)
S.panel_label(ax_c, "c")
vals["c"] = {"n_late_static": int((LS < 0).sum()),
             "n_late_temporal": int((LD < 0).sum()),
             "worst_static_s": float(LS.min()),
             "worst_event_duration_s": float(DUR[np.argmin(LS)])}

# ---------------------------------------------------------------- (d)
ms, md = LS < 0, LD < 0
ax_d.scatter(DUR[ms], -LS[ms], s=42, marker=S.MK_STATIC, facecolor=S.WARM_RED,
             edgecolor="white", linewidth=0.6, zorder=3,
             label=f"static ($n$ = {int(ms.sum())})")
ax_d.scatter(DUR[md], -LD[md], s=38, marker=S.MK_TEMPORAL, facecolor=S.TEAL,
             edgecolor="white", linewidth=0.6, zorder=4,
             label=f"temporal ($n$ = {int(md.sum())})")
lim = np.array([DUR[ms | md].min() * 0.7, DUR[ms | md].max() * 1.5])
ax_d.plot(lim, lim, color=S.GREY, lw=1.0, ls=(0, (4, 3)), zorder=1)
ax_d.set_xscale("log"); ax_d.set_yscale("log")
ax_d.set_xlabel("Duration $T$ of the event (s)")
ax_d.set_ylabel("Overshoot $t_{\\mathrm{call}} - t_{\\mathrm{haz}}$ (s)")
ax_d.set_xlim(lim[0], lim[1] * 1.4)
ax_d.set_ylim(40, 46000)
ax_d.set_xticks([1000, 3000, 10000]); ax_d.set_xticklabels(["1000", "3000", "10000"])
ax_d.set_yticks([100, 1000, 10000]); ax_d.set_yticklabels(["100", "1000", "10000"])
ax_d.xaxis.set_minor_locator(plt.NullLocator())
ax_d.yaxis.set_minor_locator(plt.NullLocator())
ax_d.spines["left"].set_bounds(40, 12000)
S.despine(ax_d)
ax_d.text(0.985, 0.655, "overshoot = $T$", transform=ax_d.transAxes,
          ha="right", va="bottom", color=S.GREY, fontsize=8)
ax_d.legend(loc="upper left", bbox_to_anchor=(-0.02, 1.02), handletextpad=0.4)
ax_d.text(0.02, 0.32,
          f"mean overshoot\nstatic {ic['late_alarms']['static']['mean_overshoot_s']:.0f} s\n"
          f"temporal {ic['late_alarms']['dynamic']['mean_overshoot_s']:.0f} s",
          transform=ax_d.transAxes, ha="left", va="top", fontsize=8.2,
          linespacing=1.5)
S.panel_label(ax_d, "d")
vals["d"] = {"mean_overshoot_static": ic["late_alarms"]["static"]["mean_overshoot_s"],
             "mean_overshoot_temporal": ic["late_alarms"]["dynamic"]["mean_overshoot_s"],
             "n_static": int(ms.sum()), "n_temporal": int(md.sum())}

fig.subplots_adjust(hspace=0.50, wspace=0.32)
png = S.save(fig, "Fig2_estimator", outdir=str(ROOT / "figure_ress"))
json.dump(vals, open(ROOT / "figure_ress" / "fig2_values.json", "w"), indent=2)
print("wrote", png)
for k, v in vals.items():
    print(f"  ({k})", json.dumps(v)[:140])
