#!/usr/bin/env python3
"""
H-restricted re-aggregation of the eight-cell factorial.

Motivation. prep_abs.py's fed_from_native() returns (T, False) when the FED(CO)
dose never reaches 1.0, so for the 86 of 160 events that never become untenable
the reference time t_haz is the END OF THE RECORD, not a tenability crossing.
Every estimator aggregated over all 160 events therefore mixes two quantities:
time to untenability on the 74 events where that is defined, and time to the end
of the test on the other 86.

Method. No model is retrained. The deposited tc_{cell}.npz files hold the alert
time per seed per event, which is the output of the alert process and is
independent of how the leads are afterwards summarised. This script re-applies
the estimator definitions of leakage/analyze.py verbatim, twice:

    Omega : all 160 events, which must reproduce leakage/factorial_results.json
    H     : the 74 events with fed_reached == True

Reproduction of the Omega column against the deposited file is asserted, so a
divergence in the H column cannot be an artefact of a changed convention.

Estimator definitions, copied from leakage/analyze.py:
    E1  per seed lead = where(finite(tc), haz - tc, 0.0); no clip;
        mean over seeds per event; then mean over events
    E2  as E1 with the per-seed lead clipped at 0 BEFORE the seed mean
    E3  per seed, over events with finite(tc) & (tc < haz): mean(haz - tc);
        then nanmean over seeds
    E4  as E3 with the median

Run from the firenose2 directory:
    cd firenose2 && python3 ../scc/h_restricted.py
"""
import json
import numpy as np
from pathlib import Path

LEAK = Path("leakage")
KEYS = ["L_fT_rel", "L_fT_fix", "L_sc_rel", "L_sc_fix",
        "A_fT_rel", "A_fT_fix", "A_sc_rel", "A_sc_fix"]
NSEED = 5

z0 = np.load(LEAK / "abs_arrays.npz", allow_pickle=True)
REACHED = z0["fed_reached"].astype(bool)
H_IDX = np.where(REACHED)[0]


def per_fire_lead(tc, haz, clip):
    lead = np.where(np.isfinite(tc), haz - tc, 0.0)
    return np.maximum(lead, 0.0) if clip else lead


def e12(td, ts, haz, idx, clip):
    D = np.mean([per_fire_lead(td[s][idx], haz[idx], clip) for s in range(NSEED)], axis=0)
    S = np.mean([per_fire_lead(ts[s][idx], haz[idx], clip) for s in range(NSEED)], axis=0)
    return float(D.mean()), float(S.mean()), float((D - S).mean())


def e34(td, ts, haz, idx, fn):
    dv, sv, wd, ws = [], [], [], []
    for s in range(NSEED):
        for arr, acc, wacc in ((td[s][idx], dv, wd), (ts[s][idx], sv, ws)):
            h = haz[idx]
            w = np.isfinite(arr) & (arr < h)
            acc.append(fn(h[w] - arr[w]) if w.any() else np.nan)
            wacc.append(w.mean())
    return (float(np.nanmean(dv)), float(np.nanmean(sv)),
            float(np.nanmean(dv) - np.nanmean(sv)),
            float(np.mean(wd)), float(np.mean(ws)))


def late_stats(tc, haz, idx):
    """Late alarms: alarmed and tc >= haz. Rate over idx; mean overshoot in s."""
    n_late, ov = [], []
    for s in range(NSEED):
        a = tc[s][idx]
        h = haz[idx]
        m = np.isfinite(a) & (a >= h)
        n_late.append(m.sum())
        ov.append(float((a[m] - h[m]).mean()) if m.any() else 0.0)
    return float(np.mean(n_late)), float(np.mean(n_late)) / len(idx), float(np.mean(ov))


def scope(td, ts, haz, idx):
    d1, s1, x1 = e12(td, ts, haz, idx, False)
    d2, s2, x2 = e12(td, ts, haz, idx, True)
    d3, s3, x3, w3d, w3s = e34(td, ts, haz, idx, np.mean)
    d4, s4, x4, _, _ = e34(td, ts, haz, idx, np.median)
    nld, qd, ovd = late_stats(td, haz, idx)
    nls, qs, ovs = late_stats(ts, haz, idx)
    return {
        "n": int(len(idx)),
        "E1": {"dyn": round(d1, 1), "sta": round(s1, 1), "delta": round(x1, 1)},
        "E2": {"dyn": round(d2, 1), "sta": round(s2, 1), "delta": round(x2, 1)},
        "E3": {"dyn": round(d3, 1), "sta": round(s3, 1), "delta": round(x3, 1),
               "win_dyn": round(w3d, 3), "win_sta": round(w3s, 3)},
        "E4": {"dyn": round(d4, 1), "sta": round(s4, 1), "delta": round(x4, 1)},
        "late": {"dynamic": {"n_mean": round(nld, 2), "q": round(qd, 4), "mean_overshoot_s": round(ovd, 1)},
                 "static": {"n_mean": round(nls, 2), "q": round(qs, 4), "mean_overshoot_s": round(ovs, 1)}},
        "identity_gap_E1_minus_E2": round(x1 - x2, 1),
        "identity_rhs_q_times_overshoot": round(qs * ovs - qd * ovd, 1),
    }


def main():
    dep = json.load(open(LEAK / "factorial_results.json"))
    dep_by_key = {c["key"]: c for c in dep["cells"]}

    out = {
        "purpose": "H-restricted re-aggregation; no model retrained, alert times reused",
        "n_omega": int(len(REACHED)), "n_H": int(REACHED.sum()),
        "n_not_reached": int((~REACHED).sum()), "seeds": NSEED,
        "substitution_rule": ("prep_abs.fed_from_native returns (T, False) when FED never reaches "
                              "1.0, so t_haz equals the record end for the non-reaching events"),
        "estimator_definitions_source": "leakage/analyze.py, copied verbatim",
        "cells": {}, "reproduction_check": {},
    }

    repro_fail = []
    for k in KEYS:
        z = np.load(LEAK / f"tc_{k}.npz")
        td, ts, haz = z["td"], z["ts"], z["haz"]
        om = scope(td, ts, haz, np.arange(len(haz)))
        hh = scope(td, ts, haz, H_IDX)
        out["cells"][k] = {"omega": om, "H": hh}

        # reproduction: Omega must match the deposited file
        d = dep_by_key[k]
        for est, dk in (("E1", "E1_unclipped"), ("E2", "E2_clipped"),
                        ("E3", "E3_cond_mean"), ("E4", "E4_cond_median")):
            got, want = om[est]["delta"], d[dk]["delta"]
            ok = abs(got - want) <= 0.15
            out["reproduction_check"][f"{k}.{est}"] = {"got": got, "deposited": want, "ok": ok}
            if not ok:
                repro_fail.append(f"{k}.{est}: got {got} deposited {want}")

        print(f"{k}  Omega E1={om['E1']['delta']:7.1f} E2={om['E2']['delta']:7.1f} "
              f"E3={om['E3']['delta']:7.1f} E4={om['E4']['delta']:7.1f}  |  "
              f"H E1={hh['E1']['delta']:7.1f} E2={hh['E2']['delta']:7.1f} "
              f"E3={hh['E3']['delta']:7.1f} E4={hh['E4']['delta']:7.1f}", flush=True)

    for s in ("omega", "H"):
        vals = [out["cells"][k][s][e]["delta"] for k in KEYS for e in ("E1", "E2", "E3", "E4")]
        e1m = np.mean([out["cells"][k][s]["E1"]["delta"] for k in KEYS])
        e2m = np.mean([out["cells"][k][s]["E2"]["delta"] for k in KEYS])
        out[f"summary_{s}"] = {
            "delta_max": round(max(vals), 1), "delta_min": round(min(vals), 1),
            "span": round(max(vals) - min(vals), 1),
            "estimator_channel_E1_minus_E2": round(float(e1m - e2m), 1),
            "cells_favouring_temporal": int(sum(1 for v in vals if v > 0)),
            "cells_total": len(vals),
        }

    out["reproduction_passed"] = not repro_fail
    out["reproduction_failures"] = repro_fail
    p = Path("../scc/h_restricted.json")
    json.dump(out, open(p, "w"), indent=2)

    print(f"\n=== reproduction of Omega against factorial_results.json: "
          f"{'PASS' if not repro_fail else 'FAIL'} ({len(repro_fail)} mismatches)")
    for f in repro_fail:
        print("   ", f)
    print("\n=== summary")
    for s in ("omega", "H"):
        q = out[f"summary_{s}"]
        print(f"  {s:6s} n={out['cells']['A_sc_fix'][s]['n']:4d}  span={q['span']:7.1f}  "
              f"max={q['delta_max']:7.1f}  min={q['delta_min']:7.1f}  "
              f"estimator channel={q['estimator_channel_E1_minus_E2']:7.1f}  "
              f"temporal-favouring {q['cells_favouring_temporal']}/{q['cells_total']}")
    print("\n=== identity closure per cell (H scope)")
    for k in KEYS:
        h = out["cells"][k]["H"]
        print(f"  {k}: gap={h['identity_gap_E1_minus_E2']:8.1f}  rhs={h['identity_rhs_q_times_overshoot']:8.1f}")
    print("\nwrote", p.resolve())


main()
