#!/usr/bin/env python3
"""
Three analyses agreed by the panel on 2026-12-05, run together.

B-1  Size-matched control at B = 2000 random 74-event subsets, replacing the
     B = 200 run, so a tail probability can be quoted with a count rather than
     as "0 of 200".

B-2  Four-way alert categories, replacing the three-way split that conflated two
     different events, plus an exact decomposition of the reported difference
     into the part contributed by events that reach the tenability threshold and
     the part contributed by events that do not. The decomposition is exact
     because E1 and E2 are means over all events:

         delta(Omega) = w_H * delta(H) + w_notH * delta(Omega\\H)

     with w_H = |H| / |Omega|. This measures directly how much the surrogate
     reference dilutes the reported difference.

B-3  The ratio |H| / |Omega| for the three benchmarks, with a note on how each
     one treats units that never reach the threshold.

Run from the firenose2 directory:
    cd firenose2 && python3 ../scc/h_bundle.py
"""
import json, glob, os
import numpy as np
from pathlib import Path

LEAK = Path("leakage")
SCC = Path("../scc")
KEYS = ["L_fT_rel", "L_fT_fix", "L_sc_rel", "L_sc_fix",
        "A_fT_rel", "A_fT_fix", "A_sc_rel", "A_sc_fix"]
NSEED = 5

z0 = np.load(LEAK / "abs_arrays.npz", allow_pickle=True)
REACHED = z0["fed_reached"].astype(bool)
H_IDX = np.where(REACHED)[0]
NOTH_IDX = np.where(~REACHED)[0]
NOMEGA = len(REACHED)
Z = {k: np.load(LEAK / f"tc_{k}.npz") for k in KEYS}


def per_fire_lead(tc, haz, clip):
    lead = np.where(np.isfinite(tc), haz - tc, 0.0)
    return np.maximum(lead, 0.0) if clip else lead


def delta_e12(td, ts, haz, idx, clip):
    D = np.mean([per_fire_lead(td[s][idx], haz[idx], clip) for s in range(NSEED)], axis=0)
    S = np.mean([per_fire_lead(ts[s][idx], haz[idx], clip) for s in range(NSEED)], axis=0)
    return float((D - S).mean())


def delta_e34(td, ts, haz, idx, fn):
    dv, sv = [], []
    for s in range(NSEED):
        for arr, acc in ((td[s][idx], dv), (ts[s][idx], sv)):
            h = haz[idx]
            w = np.isfinite(arr) & (arr < h)
            acc.append(fn(h[w] - arr[w]) if w.any() else np.nan)
    return float(np.nanmean(dv) - np.nanmean(sv))


def span_and_channel(idx):
    vals, e1 = [], []
    e2 = []
    for k in KEYS:
        z = Z[k]; td, ts, haz = z["td"], z["ts"], z["haz"]
        a = delta_e12(td, ts, haz, idx, False)
        b = delta_e12(td, ts, haz, idx, True)
        c = delta_e34(td, ts, haz, idx, np.mean)
        d = delta_e34(td, ts, haz, idx, np.median)
        vals += [a, b, c, d]; e1.append(a); e2.append(b)
    return max(vals) - min(vals), float(np.mean(e1) - np.mean(e2))


# ----------------------------------------------------------------- B-1
def b1(B=2000, seed=11):
    s_om, c_om = span_and_channel(np.arange(NOMEGA))
    s_h, c_h = span_and_channel(H_IDX)
    rng = np.random.default_rng(seed)
    sp, ch = [], []
    for _ in range(B):
        idx = np.sort(rng.choice(NOMEGA, len(H_IDX), replace=False))
        a, b = span_and_channel(idx)
        sp.append(a); ch.append(b)
    sp, ch = np.array(sp), np.array(ch)
    n_sp = int((sp >= s_h).sum()); n_ch = int((ch >= c_h).sum())
    return {
        "B": B, "subset_size": int(len(H_IDX)),
        "omega": {"span": round(s_om, 1), "channel": round(c_om, 1)},
        "H": {"span": round(s_h, 1), "channel": round(c_h, 1)},
        "random_subsets": {
            "span_mean": round(float(sp.mean()), 1), "span_sd": round(float(sp.std()), 1),
            "span_ci95": [round(float(np.percentile(sp, 2.5)), 1), round(float(np.percentile(sp, 97.5)), 1)],
            "span_max": round(float(sp.max()), 1),
            "channel_mean": round(float(ch.mean()), 1), "channel_sd": round(float(ch.std()), 1),
            "channel_ci95": [round(float(np.percentile(ch, 2.5)), 1), round(float(np.percentile(ch, 97.5)), 1)],
            "channel_max": round(float(ch.max()), 1),
            "n_span_ge_H": n_sp, "frac_span_ge_H": round(n_sp / B, 5),
            "n_channel_ge_H": n_ch, "frac_channel_ge_H": round(n_ch / B, 5),
        },
        "reading": ("Size-matched subsets isolate the effect of n from the effect of restricting "
                    "to H. Counts, not just fractions, are reported so the tail is auditable."),
    }


# ----------------------------------------------------------------- B-2
def b2():
    """Four-way categories and the exact H / not-H decomposition of the delta."""
    w_H = len(H_IDX) / NOMEGA
    w_N = len(NOTH_IDX) / NOMEGA
    cells = {}
    for k in KEYS:
        z = Z[k]; td, ts, haz = z["td"], z["ts"], z["haz"]
        cat = {}
        for name, tc in (("dynamic", td), ("static", ts)):
            c = {"before_hazard_in_H": [], "late_in_H": [],
                 "alarm_on_event_without_hazard": [], "silent": []}
            for s in range(NSEED):
                a = tc[s]
                fin = np.isfinite(a)
                inH = REACHED
                c["before_hazard_in_H"].append(float((fin & inH & (a < haz)).mean()))
                c["late_in_H"].append(float((fin & inH & (a >= haz)).mean()))
                c["alarm_on_event_without_hazard"].append(float((fin & ~inH).mean()))
                c["silent"].append(float((~fin).mean()))
            cat[name] = {kk: round(float(np.mean(v)), 5) for kk, v in c.items()}
            cat[name]["sum"] = round(sum(cat[name].values()), 6)
        dec = {}
        for est, clip in (("E1", False), ("E2", True)):
            d_om = delta_e12(td, ts, haz, np.arange(NOMEGA), clip)
            d_h = delta_e12(td, ts, haz, H_IDX, clip)
            d_n = delta_e12(td, ts, haz, NOTH_IDX, clip)
            dec[est] = {
                "delta_omega": round(d_om, 1),
                "delta_H": round(d_h, 1), "delta_notH": round(d_n, 1),
                "w_H": round(w_H, 4), "w_notH": round(w_N, 4),
                "contrib_H": round(w_H * d_h, 1), "contrib_notH": round(w_N * d_n, 1),
                "recomposed": round(w_H * d_h + w_N * d_n, 1),
                "recomposition_residual": round(d_om - (w_H * d_h + w_N * d_n), 6),
                "dilution_factor_H_over_omega": (round(d_h / d_om, 3)
                                                 if abs(d_om) > 1e-9 else None),
            }
        cells[k] = {"categories": cat, "decomposition": dec}
    return {
        "categories_note": ("The previous three-way split called every non-late alarm "
                            "'before_hazard'. On events that never reach the threshold there is "
                            "no hazard to precede, so those alarms are now their own category."),
        "decomposition_note": ("delta(Omega) = w_H*delta(H) + w_notH*delta(Omega\\H) is exact for "
                               "E1 and E2 because both are means over all events. The residual "
                               "column confirms closure."),
        "cells": cells,
    }


# ----------------------------------------------------------------- B-3
def b3():
    rows = []
    rows.append({
        "benchmark": "NIST Fire Calorimetry Database (this corpus)",
        "unit": "instrumented fire test",
        "threshold": "FED(CO) cumulative dose = 1.0 (Purser form)",
        "n_omega": NOMEGA, "n_H": int(REACHED.sum()),
        "ratio_H_over_omega": round(float(REACHED.mean()), 4),
        "source": "abs_arrays.npz: fed_reached",
        "treatment_of_non_reaching": ("t_haz is set to the record end by "
                                      "prep_abs.fed_from_native, so a surrogate reference enters "
                                      "the summary for 86 of 160 events"),
        "measured": True,
    })
    # C-MAPSS: every training unit is carried to failure
    cm = {}
    base = Path("../scc/data/cmapss_extracted")
    for f in sorted(glob.glob(str(base / "train_FD00*.txt"))):
        a = np.loadtxt(f)
        units = np.unique(a[:, 0])
        cm[os.path.basename(f)] = int(len(units))
    rows.append({
        "benchmark": "C-MAPSS turbofan degradation (train partitions)",
        "unit": "engine",
        "threshold": "failure, which is where each training record ends",
        "n_omega": int(sum(cm.values())), "n_H": int(sum(cm.values())),
        "ratio_H_over_omega": 1.0,
        "source": ("train_FD001-004.txt unit counts; run-to-failure property stated by the "
                   "dataset's own benchmarking paper (10.36001/ijphm.2014.v5i2.2236): "
                   "'five run-to-failure C-MAPSS datasets'"),
        "treatment_of_non_reaching": "not applicable: there are none",
        "per_partition_units": cm,
        "measured": True,
    })
    # PhysioNet: sepsis onset is the threshold analogue
    pn = json.load(open(SCC / "physionet_d0d1.json"))
    rows.append({
        "benchmark": "PhysioNet/CinC 2019 (training set A)",
        "unit": "ICU stay",
        "threshold": "Sepsis-3 onset t_sepsis",
        "n_omega": pn["n_patients"], "n_H": pn["n_sepsis"],
        "ratio_H_over_omega": round(pn["n_sepsis"] / pn["n_patients"], 4),
        "ratio_within_septic_cohort": 1.0,
        "source": "physionet_d0d1.json",
        "treatment_of_non_reaching": ("the official utility function scores non-septic stays on a "
                                      "separate false-alarm branch rather than entering them into "
                                      "an earliness mean, so no surrogate reference is created; "
                                      "earliness is reported on the septic cohort, where the "
                                      "ratio is 1.0 by construction"),
        "measured": True,
    })
    return {
        "note": ("The ratio matters because, as B-2 shows, events without a threshold crossing "
                 "dilute a reported difference when a surrogate reference lets them enter the "
                 "mean. A benchmark can avoid the dilution either by having a ratio of 1 or by "
                 "scoring the non-reaching units on a separate branch."),
        "rows": rows,
    }


def main():
    out = {"date": "2026-12-05", "B1_control": b1(), "B2_categories_and_decomposition": b2(),
           "B3_reach_ratio": b3()}
    p = SCC / "h_bundle.json"
    json.dump(out, open(p, "w"), indent=2, ensure_ascii=False)

    c = out["B1_control"]
    print("=== B-1  size-matched control, B =", c["B"])
    print(f"  Omega(160): span={c['omega']['span']:7.1f}  channel={c['omega']['channel']:7.1f}")
    print(f"  H    ( 74): span={c['H']['span']:7.1f}  channel={c['H']['channel']:7.1f}")
    r = c["random_subsets"]
    print(f"  random 74 : span={r['span_mean']:7.1f} +- {r['span_sd']:.1f}  "
          f"95% {r['span_ci95']}  max={r['span_max']}")
    print(f"              channel={r['channel_mean']:7.1f} +- {r['channel_sd']:.1f}  "
          f"95% {r['channel_ci95']}  max={r['channel_max']}")
    print(f"  span    >= H : {r['n_span_ge_H']}/{c['B']}  (p = {r['frac_span_ge_H']})")
    print(f"  channel >= H : {r['n_channel_ge_H']}/{c['B']}  (p = {r['frac_channel_ge_H']})")

    print("\n=== B-2  four-way categories, A_sc_fix (leak-free), 5-seed means")
    for m in ("dynamic", "static"):
        v = out["B2_categories_and_decomposition"]["cells"]["A_sc_fix"]["categories"][m]
        print(f"  {m:8s} beforeH_in_H={v['before_hazard_in_H']:.4f}  late_in_H={v['late_in_H']:.4f}  "
              f"alarm_no_hazard={v['alarm_on_event_without_hazard']:.4f}  silent={v['silent']:.4f}  "
              f"(sum {v['sum']})")

    print("\n=== B-2  decomposition of delta into H and Omega\\H parts")
    print(f"  {'cell':10s} {'est':3s} {'d(Om)':>8s} {'d(H)':>8s} {'d(notH)':>9s} "
          f"{'contrH':>8s} {'contrN':>8s} {'resid':>8s}")
    for k in KEYS:
        for est in ("E1", "E2"):
            d = out["B2_categories_and_decomposition"]["cells"][k]["decomposition"][est]
            print(f"  {k:10s} {est:3s} {d['delta_omega']:8.1f} {d['delta_H']:8.1f} "
                  f"{d['delta_notH']:9.1f} {d['contrib_H']:8.1f} {d['contrib_notH']:8.1f} "
                  f"{d['recomposition_residual']:8.4f}")

    print("\n=== B-3  reach ratio |H|/|Omega|")
    for row in out["B3_reach_ratio"]["rows"]:
        extra = ""
        if "ratio_within_septic_cohort" in row:
            extra = f"  (within affected cohort 1.00)"
        print(f"  {row['benchmark'][:46]:46s} {row['n_H']:>6}/{row['n_omega']:<6} "
              f"= {row['ratio_H_over_omega']:.4f}{extra}")
    print("\nwrote", p.resolve())


main()
