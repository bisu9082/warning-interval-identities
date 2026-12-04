#!/usr/bin/env python3
"""SCC diagnostic on the NIST fire corpus. Establishes the reference values
that any other dataset is compared against."""
import json, sys
import numpy as np
sys.path.insert(0, ".")
from scc_diagnostic import d1, d2, verdict

F = "/sessions/hopeful-clever-ride/mnt/claude_research/firenose2/leakage"
z = np.load(f"{F}/abs_arrays.npz", allow_pickle=True)
dur = z["dur"].astype(float)
haz = z["t_haz"].astype(float)

R = {"D1": d1(dur, "NIST FCD (fire, n=160)")}

# D2 from the leak-free configuration, 5 seeds, both representations
for rep_name, key in (("temporal", "td"), ("static", "ts")):
    tc = np.load(f"{F}/tc_A_sc_fix.npz", allow_pickle=True)
    t = np.asarray(tc[key], dtype=float)          # (5 seeds, 160 units)
    h = np.asarray(tc["haz"], dtype=float)
    noalert = np.isnan(t)
    late = (~noalert) & (t >= h[None, :])
    # unit-level rates averaged over seeds
    R[f"D2_{rep_name}"] = d2(dur, late.mean(0) > 0.5, noalert.mean(0) > 0.5,
                             f"NIST FCD / {rep_name} / leak-free config")

R["verdict_temporal"] = verdict(R["D1"], R["D2_temporal"])
R["verdict_static"]   = verdict(R["D1"], R["D2_static"])
json.dump(R, open("fire_reference.json", "w"), indent=2)

print("=== D1  heavy tail ===")
for k in ("n_units","scale_min","scale_max","scale_median","sd_log_scale",
          "max_over_min","headroom_ratio_p90_p10","skew_log"):
    print(f"  {k:<26} {R['D1'][k]}")
for rep in ("temporal","static"):
    D = R[f"D2_{rep}"]
    print(f"\n=== D2  {rep} ===")
    print(f"  late {D['late_rate_overall']:.3f}  noalert {D['noalert_rate_overall']:.3f}"
          f"  fail {D['fail_rate_overall']:.3f}")
    print(f"  corr(log scale, fail) r={D['corr_logscale_fail']['r']:+.3f} "
          f"p={D['corr_logscale_fail']['p']:.2e}")
    print(f"  {'bin':>4}{'n':>5}{'median':>9}{'late':>8}{'noalert':>9}{'fail':>8}")
    for b in D["bins"]:
        print(f"  {b['bin']:>4}{b['n']:>5}{b['scale_median']:>9.0f}"
              f"{b['late_rate']:>8.3f}{b['noalert_rate']:>9.3f}{b['fail_rate']:>8.3f}")
    print(f"  fail(longest)-fail(shortest) = {D['fail_rate_longest_minus_shortest']:+.3f}")
print("\n=== 판정 ===")
for rep in ("temporal","static"):
    v = R[f"verdict_{rep}"]
    print(f"  {rep:<9} D1={v['D1_heavy_tail']}  D2={v['D2_failure_tracks_scale']}"
          f"  both={v['both_conditions']}  (r={v['corr_logscale_fail']:+.3f})")
