#!/usr/bin/env python3
"""
B-4  FED threshold sweep: does lowering the tenability threshold raise |H|/|Omega|
     and shrink the dilution, as the decomposition predicts?

The decomposition established in h_bundle.py is exact:

    delta(Omega) = w_H * delta(H) + w_N * delta(Omega\\H),   w_H = |H| / |Omega|

and delta(Omega\\H) was negative in all eight cells, which is why including the
non-reaching events pulls the reported difference down. If that reading is
right, raising w_H by lowering the FED threshold must move delta(Omega) toward
delta(H) and reduce the gap between them. This script tests that prediction.

Method. The alert process does not use t_haz: run_cells.py decides an alarm from
the classifier's sustained-confidence rule alone, and only afterwards subtracts
the alert time from t_haz. The deposited alert times are therefore valid for any
threshold, so no model is retrained. Only t_haz and fed_reached are recomputed,
on NATIVE sampling, with the loader and FED form of prep_abs.py reused verbatim
and the threshold made a parameter.

Reproduction gate. At theta = 1.0 the recomputed t_haz and fed_reached must equal
the deposited abs_arrays.npz values exactly, event for event. The sweep is only
reported if that gate passes.

Run from the firenose2 directory:
    cd firenose2 && python3 ../scc/fed_threshold_sweep.py
"""
import json
import numpy as np
import pandas as pd
from pathlib import Path

DATA = Path("data/raw/nist_fcd")
LEAK = Path("leakage")
SCC = Path("../scc")
CLASS_DIRS = {0: "C1_wood", 1: "C2_polymer", 2: "C3_textile", 3: "C4_composite"}
CH = ["HRR", "CO2", "CO", "Smoke"]
KEYS = ["L_fT_rel", "L_fT_fix", "L_sc_rel", "L_sc_fix",
        "A_fT_rel", "A_fT_fix", "A_sc_rel", "A_sc_fix"]
NSEED = 5
THETAS = [0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0]


# --- loader and FED form copied from leakage/prep_abs.py -------------------
def _col(df, *keys):
    for c in df.columns:
        cl = c.lower()
        if all(k in cl for k in keys):
            return c
    return None


def parse(fp):
    try:
        df = pd.read_csv(fp)
    except Exception:
        return None
    tcol = _col(df, "time")
    if tcol is None:
        return None
    t = pd.to_numeric(df[tcol], errors="coerce").values
    raw = {"HRR": _col(df, "heat", "release"), "CO2": _col(df, "co2"),
           "CO": _col(df, "co", "vol"),
           "Smoke": _col(df, "ksmoke") or _col(df, "smoke")}
    def grab(c):
        return None if c is None else pd.to_numeric(df[c], errors="coerce").values
    raw = {k: grab(v) for k, v in raw.items()}
    m = ~np.isnan(t); t = t[m]
    if t.size < 5:
        return None
    keep = t >= 0
    if keep.sum() < 5:
        keep = np.ones(len(t), bool)
    tk = t[keep]; T = float(tk.max() - tk.min())
    if T <= 0:
        return None
    ts = tk - tk.min()
    vals = {}
    for ch in CH:
        v = raw[ch]
        vals[ch] = None if v is None else np.nan_to_num(np.clip(np.asarray(v, float)[m][keep], 0, None))
    return ts, vals, T


def fed_from_native(ts, vals, T, theta):
    """FED(CO), Purser form, with the tenability threshold as a parameter."""
    co = vals["CO"]
    if co is None:
        return T, False
    dt_min = np.diff(ts, prepend=ts[0]) / 60.0
    fed = np.cumsum(co * 1e6 / 35000.0 * dt_min)
    idx = np.where(fed >= theta)[0]
    if idx.size:
        return float(ts[idx[0]]), True
    return float(T), False


# --- estimators, copied from leakage/analyze.py ---------------------------
def per_fire_lead(tc, haz, clip):
    lead = np.where(np.isfinite(tc), haz - tc, 0.0)
    return np.maximum(lead, 0.0) if clip else lead


def delta_e12(td, ts_, haz, idx, clip):
    if len(idx) == 0:
        return float("nan")
    D = np.mean([per_fire_lead(td[s][idx], haz[idx], clip) for s in range(NSEED)], axis=0)
    S = np.mean([per_fire_lead(ts_[s][idx], haz[idx], clip) for s in range(NSEED)], axis=0)
    return float((D - S).mean())


def delta_e34(td, ts_, haz, idx, fn):
    if len(idx) == 0:
        return float("nan")
    dv, sv = [], []
    for s in range(NSEED):
        for arr, acc in ((td[s][idx], dv), (ts_[s][idx], sv)):
            h = haz[idx]
            w = np.isfinite(arr) & (arr < h)
            acc.append(fn(h[w] - arr[w]) if w.any() else np.nan)
    return float(np.nanmean(dv) - np.nanmean(sv))


def main():
    # recompute t_haz for every theta, in the deposited event order
    dep = np.load(LEAK / "abs_arrays.npz", allow_pickle=True)
    dep_names = [str(x) for x in dep["names"]]
    rec = {th: {} for th in THETAS}
    durs = {}
    for lab, d in CLASS_DIRS.items():
        for fp in sorted((DATA / d).glob("*.csv")):
            r = parse(fp)
            if r is None:
                continue
            ts_, vals, T = r
            durs[fp.name] = T
            for th in THETAS:
                rec[th][fp.name] = fed_from_native(ts_, vals, T, th)

    missing = [n for n in dep_names if n not in rec[1.0]]
    if missing:
        raise SystemExit(f"events in the deposited array not reparsed: {missing[:5]}")

    HAZ = {th: np.array([rec[th][n][0] for n in dep_names]) for th in THETAS}
    RCH = {th: np.array([rec[th][n][1] for n in dep_names]) for th in THETAS}

    # reproduction gate at theta = 1.0
    gate = {
        "t_haz_max_abs_diff": float(np.max(np.abs(HAZ[1.0] - dep["t_haz"]))),
        "fed_reached_mismatches": int((RCH[1.0] != dep["fed_reached"].astype(bool)).sum()),
    }
    gate["passed"] = gate["t_haz_max_abs_diff"] < 1e-9 and gate["fed_reached_mismatches"] == 0
    print(f"=== reproduction gate at theta=1.0: "
          f"{'PASS' if gate['passed'] else 'FAIL'}  "
          f"max|dt_haz|={gate['t_haz_max_abs_diff']:.2e}  "
          f"reached mismatches={gate['fed_reached_mismatches']}")
    if not gate["passed"]:
        raise SystemExit("gate failed; sweep not reported")

    Z = {k: np.load(LEAK / f"tc_{k}.npz") for k in KEYS}
    NOM = len(dep_names)
    rows = []
    for th in THETAS:
        haz, reached = HAZ[th], RCH[th]
        H = np.where(reached)[0]; Nn = np.where(~reached)[0]
        w_H = len(H) / NOM
        vals_om, vals_H, e1o, e2o, dH, dN = [], [], [], [], [], []
        for k in KEYS:
            td, ts_ = Z[k]["td"], Z[k]["ts"]
            a = delta_e12(td, ts_, haz, np.arange(NOM), False)
            b = delta_e12(td, ts_, haz, np.arange(NOM), True)
            c = delta_e34(td, ts_, haz, np.arange(NOM), np.mean)
            d = delta_e34(td, ts_, haz, np.arange(NOM), np.median)
            vals_om += [a, b, c, d]; e1o.append(a); e2o.append(b)
            for e in (delta_e12(td, ts_, haz, H, False), delta_e12(td, ts_, haz, H, True),
                      delta_e34(td, ts_, haz, H, np.mean), delta_e34(td, ts_, haz, H, np.median)):
                vals_H.append(e)
            dH.append(delta_e12(td, ts_, haz, H, False))
            dN.append(delta_e12(td, ts_, haz, Nn, False) if len(Nn) else float("nan"))
        row = {
            "theta": th, "n_H": int(len(H)), "w_H": round(w_H, 4),
            "span_omega": round(max(vals_om) - min(vals_om), 1),
            "span_H": round(float(np.nanmax(vals_H) - np.nanmin(vals_H)), 1),
            "channel_omega": round(float(np.mean(e1o) - np.mean(e2o)), 1),
            "mean_delta_H_E1": round(float(np.nanmean(dH)), 1),
            "mean_delta_notH_E1": round(float(np.nanmean(dN)), 1) if len(Nn) else None,
            "mean_delta_omega_E1": round(float(np.mean(e1o)), 1),
            "dilution_gap_E1": round(float(np.nanmean(dH) - np.mean(e1o)), 1),
            "n_notH": int(len(Nn)),
        }
        rows.append(row)
        print(f"  theta={th:<4} n_H={row['n_H']:>3}  w_H={row['w_H']:.4f}  "
              f"span(Om)={row['span_omega']:7.1f}  span(H)={row['span_H']:7.1f}  "
              f"d(Om)={row['mean_delta_omega_E1']:7.1f}  d(H)={row['mean_delta_H_E1']:7.1f}  "
              f"d(notH)={str(row['mean_delta_notH_E1']):>7}  gap={row['dilution_gap_E1']:7.1f}")

    # correlation of w_H with the dilution gap
    wh = np.array([r["w_H"] for r in rows])
    gp = np.array([r["dilution_gap_E1"] for r in rows])
    ok = np.isfinite(gp)
    corr = float(np.corrcoef(wh[ok], gp[ok])[0, 1]) if ok.sum() > 2 else float("nan")

    out = {
        "purpose": ("Test the decomposition's prediction that raising |H|/|Omega| reduces the "
                    "dilution of the reported difference"),
        "date": "2026-12-05",
        "method": ("alert times reused from tc_*.npz (threshold independent); only t_haz and "
                   "fed_reached recomputed on native sampling with prep_abs's loader and FED form"),
        "reproduction_gate_theta_1": gate,
        "thetas": THETAS, "rows": rows,
        "corr_wH_vs_dilution_gap": round(corr, 4),
        "prediction": ("dilution gap d(H) - d(Omega) should fall toward zero as w_H rises "
                       "toward 1, because the diluting mass shrinks"),
        "canonical_control": ("h_bundle.json B1_control, B=2000. "
                              "h_restricted_control.json (B=200) is SUPERSEDED."),
    }
    p = SCC / "fed_threshold_sweep.json"
    json.dump(out, open(p, "w"), indent=2)
    print(f"\n  corr(w_H, dilution gap) = {corr:+.4f}")
    print("wrote", p.resolve())


main()
