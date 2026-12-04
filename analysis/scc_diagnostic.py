#!/usr/bin/env python3
"""Scale-coupled censoring (SCC) diagnostic.

A reported warning interval is distorted without bound when two conditions hold
together:

  D1  the per-unit time scale is heavy tailed
      -> SD of log(unit scale), and the max/min ratio

  D2  the units that the detector fails on are the long ones
      -> association between unit scale and P(late alarm) / P(no alarm)

D1 needs no model and can be computed from the raw data before anything is
trained. D2 needs an alerting rule, so it is computed once a baseline exists.

This module is domain agnostic. Call `d1` with the per-unit scale, and `d2`
with the scale plus per-unit outcome flags.
"""
import json
import numpy as np
from scipy import stats


def d1(scale, name="dataset"):
    """Heavy-tail diagnostic on the per-unit time scale."""
    s = np.asarray(scale, dtype=float)
    s = s[np.isfinite(s) & (s > 0)]
    ls = np.log(s)
    out = {
        "dataset": name, "n_units": int(s.size),
        "scale_min": float(s.min()), "scale_max": float(s.max()),
        "scale_median": float(np.median(s)),
        "sd_log_scale": float(ls.std()),
        "max_over_min": float(s.max() / s.min()),
        "iqr_ratio_q75_q25": float(np.percentile(s, 75) / np.percentile(s, 25)),
        "skew_log": float(stats.skew(ls)),
    }
    # overshoot headroom available on the longest decile vs the shortest
    q10, q90 = np.percentile(s, 10), np.percentile(s, 90)
    out["headroom_ratio_p90_p10"] = float(q90 / q10)
    return out


def d2(scale, late, noalert, name="dataset", n_bins=5):
    """Association between unit scale and detector failure.

    late    : bool per unit, alarm arrived after the event
    noalert : bool per unit, no alarm at all
    """
    s = np.asarray(scale, dtype=float)
    late = np.asarray(late, dtype=bool)
    noa = np.asarray(noalert, dtype=bool)
    fail = late | noa
    ls = np.log(s)

    def ptbis(flag):
        if flag.sum() in (0, flag.size):
            return float("nan"), float("nan")
        r, p = stats.pointbiserialr(flag.astype(float), ls)
        return float(r), float(p)

    r_late, p_late = ptbis(late)
    r_noa, p_noa = ptbis(noa)
    r_fail, p_fail = ptbis(fail)

    edges = np.quantile(s, np.linspace(0, 1, n_bins + 1))
    edges[-1] *= 1.000001
    idx = np.clip(np.digitize(s, edges[1:-1]), 0, n_bins - 1)
    bins = []
    for b in range(n_bins):
        m = idx == b
        bins.append({"bin": b + 1, "n": int(m.sum()),
                     "scale_median": float(np.median(s[m])) if m.any() else None,
                     "late_rate": float(late[m].mean()) if m.any() else None,
                     "noalert_rate": float(noa[m].mean()) if m.any() else None,
                     "fail_rate": float(fail[m].mean()) if m.any() else None})

    out = {"dataset": name, "n_units": int(s.size),
           "late_rate_overall": float(late.mean()),
           "noalert_rate_overall": float(noa.mean()),
           "fail_rate_overall": float(fail.mean()),
           "corr_logscale_late": {"r": r_late, "p": p_late},
           "corr_logscale_noalert": {"r": r_noa, "p": p_noa},
           "corr_logscale_fail": {"r": r_fail, "p": p_fail},
           "bins": bins}
    if bins[0]["fail_rate"] is not None and bins[-1]["fail_rate"] is not None:
        out["fail_rate_longest_minus_shortest"] = float(
            bins[-1]["fail_rate"] - bins[0]["fail_rate"])
    return out


def verdict(d1_out, d2_out=None):
    """Screening verdict. Thresholds are descriptive, not inferential."""
    sd = d1_out["sd_log_scale"]
    v = {"sd_log_scale": sd,
         "D1_heavy_tail": bool(sd >= 0.5),
         "D1_note": "SD of log scale >= 0.5 taken as the screening level; "
                    "the NIST fire corpus sits at 0.78"}
    if d2_out is not None:
        r = d2_out["corr_logscale_fail"]["r"]
        v["corr_logscale_fail"] = r
        v["D2_failure_tracks_scale"] = bool(np.isfinite(r) and r > 0.1)
        v["both_conditions"] = bool(v["D1_heavy_tail"] and v["D2_failure_tracks_scale"])
    return v


if __name__ == "__main__":
    print(__doc__)
