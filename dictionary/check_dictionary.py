#!/usr/bin/env python3
"""
Assert every value in QUANTITY_DICTIONARY.md against its deposited source.

Run from claude_research/scc. Exits nonzero on any mismatch so the dictionary
cannot drift away from the data it documents.

    python3 check_dictionary.py
"""
import json, sys, numpy as np
from pathlib import Path

SCC = Path(__file__).resolve().parent
LEAK = SCC.parent / "firenose2" / "leakage"
STEP4 = SCC.parent / "firenose2" / "Step4"

fails, checks = [], 0

def ck(label, got, want, tol=0.0):
    global checks
    checks += 1
    ok = (got == want) if tol == 0 else (abs(float(got) - float(want)) <= tol)
    print(f"  {'OK  ' if ok else 'FAIL'}  {label}: got {got!r} want {want!r}")
    if not ok:
        fails.append(label)

def jload(p):
    return json.load(open(p))

print("D-1  denominator sets")
arr = np.load(LEAK / "abs_arrays.npz", allow_pickle=True)
reached = arr["fed_reached"].astype(bool)
ck("|Omega|", int(len(arr["y"])), 160)
ck("|H| (fed_reached True)", int(reached.sum()), 74)
ck("|Omega\\H|", int((~reached).sum()), 86)

print("\nD-2  t_haz substitution rule for Omega\\H")
haz, dur = arr["t_haz"], arr["dur"]
ck("non-reaching events with t_haz == dur", int((haz[~reached] == dur[~reached]).sum()), 86)
ck("reaching events with t_haz < dur", int((haz[reached] < dur[reached]).sum()), 74)

print("\nD-3  q denominator is Omega, not H")
ic = jload(LEAK / "identity_check.json")
for rep, key in (("static", "static"), ("temporal", "dynamic")):
    la = ic["late_alarms"][key]
    ck(f"q_{rep} == n/160", round(la["n"] / 160.0, 6), round(la["q"], 6), 1e-9)
    assert abs(la["n"] / 74.0 - la["q"]) > 1e-6, "q must NOT be n/|H|"
print("  OK    q is not n/|H| for either method")
checks += 1

print("\nD-4  bias identity closes")
ck("gap == E1delta - E2delta",
   round(ic["E1_unclipped"]["delta"] - ic["E2_clipped"]["delta"], 6),
   round(ic["delta_E1_minus_delta_E2"], 6), 1e-6)
rhs = (ic["late_alarms"]["static"]["q"] * ic["late_alarms"]["static"]["mean_overshoot_s"]
       - ic["late_alarms"]["dynamic"]["q"] * ic["late_alarms"]["dynamic"]["mean_overshoot_s"])
ck("rhs == q_s*o_s - q_t*o_t", round(rhs, 6),
   round(ic["identity_rhs_q_times_overshoot"], 6), 1e-6)
ck("|residual| < 1e-10 s", abs(ic["residual_s"]) < 1e-10, True)

print("\nD-5  seed convention: fire_reference D2 is single seed (integer counts)")
fr = jload(SCC / "fire_reference.json")
for rep in ("temporal", "static"):
    d2 = fr[f"D2_{rep}"]
    n_late = d2["late_rate_overall"] * 160
    ck(f"D2_{rep} late count is integer", abs(n_late - round(n_late)) < 1e-9, True)

print("\nD-6  seed convention: alert_outcomes is a 5-seed mean (non-integer counts)")
ao = jload(LEAK / "alert_outcomes.json")
for rep in ("temporal", "static"):
    n_late = ao["A_sc_fix"][rep]["late"] * 160
    ck(f"A_sc_fix/{rep} late count is NOT integer", abs(n_late - round(n_late)) > 1e-9, True)

print("\nD-7  alert categories partition Omega")
for cfg in ao:
    for rep in ao[cfg]:
        v = ao[cfg][rep]
        ck(f"{cfg}/{rep} sums to 1", round(v["no_call"] + v["before_hazard"] + v["late"], 6), 1.0, 1e-6)

print("\nD-8  corpus figures quoted in the manuscript")
es = jload(STEP4 / "experiment_summary.json")
ck("T_min", es["dataset"]["duration_s"]["min"], 308.0)
ck("T_med", es["dataset"]["duration_s"]["median"], 2168.5)
ck("T_max", es["dataset"]["duration_s"]["max"], 15567.0)
ck("sd log T", round(fr["D1"]["sd_log_scale"], 4), 0.7804, 1e-4)

print("\nD-9  Monte Carlo oracle sweep endpoints")
mo = jload(LEAK / "montecarlo_oracle.json")
sw = {r["sigma"]: r for r in mo["sigma_sweep_oracle"]}
ck("sigma=1.5 E1", sw[1.5]["E1"], 181.0)
ck("sigma=1.5 oracle (NOT zero)", sw[1.5]["orc"], 7.2)
ck("sigma=0.2 E1", sw[0.2]["E1"], 21.7)

print("\nD-10 whole-record classification is the 23-descriptor run")
wr = jload(LEAK / "wholerecord23.json")
ck("n_features temporal", wr["n_features"]["temporal"], 23)
ck("macro-F1 temporal", round(wr["temporal"]["f1_mean"], 4), 0.6925, 1e-4)
ck("macro-F1 static", round(wr["static"]["f1_mean"], 4), 0.6575, 1e-4)
ck("35-descriptor value differs (must not be mixed)",
   round(es["H1_classification"]["R1_temporal"]["f1_mean"], 4), 0.7097, 1e-4)

print("\nD-11 known defect is still present and still unused")
ef = jload(LEAK / "estimator_finding.json")
ck("estimator_finding share is the wrong 0.729", round(ef["share_of_delta_from_estimator"], 3), 0.729)
ck("identity_check share is the right 0.6106",
   round(ic["share_of_delta_from_estimator"], 4), 0.6106, 1e-4)

print("\nD-12 pipeline convention: legacy and factorial are distinct")
# the composite (legacy) value must NOT be reproducible by any factorial cell,
# which is what makes mixing them an error rather than a rounding difference
import glob
leg = ic["E1_unclipped"]["delta"]
closest, closest_key = None, None
for p in sorted(glob.glob(str(LEAK / "tc_*.npz"))):
    z = np.load(p)
    td, ts, haz = z["td"], z["ts"], z["haz"]
    d = (np.where(np.isfinite(td[0]), haz - td[0], 0.0).mean()
         - np.where(np.isfinite(ts[0]), haz - ts[0], 0.0).mean())
    if closest is None or abs(d - leg) < abs(closest - leg):
        closest, closest_key = d, Path(p).stem
ck("composite 290.5 is not reproduced by any factorial cell (seed 0)",
   abs(closest - leg) > 50.0, True)
print(f"        nearest factorial cell {closest_key}: {closest:.1f} vs composite {leg:.1f}")
# reference times agree on membership but not on value
arr2 = np.load(LEAK / "abs_arrays.npz", allow_pickle=True)
X = np.load(SCC.parent / "firenose2" / "Step4" / "X.npy")
dur_s = np.load(SCC.parent / "firenose2" / "Step4" / "dur.npy")
L301 = 301
G = np.linspace(0, 1, L301)
def fed_legacy(s, d):
    co = s[2]; dt = (d / (L301 - 1)) / 60.0
    f = np.cumsum(co * 1e6 / 35000.0) * dt
    i = np.where(f >= 1.0)[0]
    return (G[i[0]] * d, True) if i.size else (d, False)
hl = np.array([fed_legacy(X[i], dur_s[i])[0] for i in range(len(dur_s))])
rl = np.array([fed_legacy(X[i], dur_s[i])[1] for i in range(len(dur_s))])
ck("both routes classify the same events as reaching",
   int((rl != arr2["fed_reached"].astype(bool)).sum()), 0)
both = rl & arr2["fed_reached"].astype(bool)
med = float(np.median(np.abs(hl[both] - arr2["t_haz"][both])))
ck("t_haz median difference on H is the documented 2.9 s", round(med, 1), 2.9, 0.05)

print(f"\n{'=' * 60}\n{checks} checks, {len(fails)} failures")
if fails:
    print("FAILED:")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("dictionary agrees with deposited data")
