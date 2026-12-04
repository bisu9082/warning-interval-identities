#!/usr/bin/env python3
"""D1 (heavy tail) on C-MAPSS. Unit scale = engine lifetime in cycles, from the
training sets where every unit is run to failure.
Usage: python3 run_cmapss_d1.py <extracted_dir>   (data dir passed as argument;
never added to sys.path)"""
import sys, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from scc_diagnostic import d1

root = sys.argv[1]
def lifetimes(fd):
    units = np.loadtxt(os.path.join(root, f"train_{fd}.txt"), usecols=(0,)).astype(int)
    _, counts = np.unique(units, return_counts=True)
    return counts.astype(float)

out, pooled = {}, []
hdr = f"{'set':<10}{'n':>5}{'min':>7}{'max':>7}{'median':>8}{'sd_log':>9}{'max/min':>9}{'p90/p10':>9}"
print(hdr); print("-"*len(hdr))
for fd in ("FD001","FD002","FD003","FD004"):
    life = lifetimes(fd); pooled.append(life)
    r = d1(life, f"C-MAPSS {fd}"); out[fd] = r
    print(f"{fd:<10}{r['n_units']:>5}{r['scale_min']:>7.0f}{r['scale_max']:>7.0f}"
          f"{r['scale_median']:>8.0f}{r['sd_log_scale']:>9.3f}"
          f"{r['max_over_min']:>9.2f}{r['headroom_ratio_p90_p10']:>9.2f}")
r = d1(np.concatenate(pooled), "C-MAPSS pooled"); out["pooled"] = r
print(f"{'pooled':<10}{r['n_units']:>5}{r['scale_min']:>7.0f}{r['scale_max']:>7.0f}"
      f"{r['scale_median']:>8.0f}{r['sd_log_scale']:>9.3f}"
      f"{r['max_over_min']:>9.2f}{r['headroom_ratio_p90_p10']:>9.2f}")
print("-"*len(hdr))
fire = json.load(open(os.path.join(HERE,"fire_reference.json")))["D1"]; out["fire_reference"] = fire
print(f"{'NIST fire':<10}{fire['n_units']:>5}{fire['scale_min']:>7.0f}{fire['scale_max']:>7.0f}"
      f"{fire['scale_median']:>8.0f}{fire['sd_log_scale']:>9.3f}"
      f"{fire['max_over_min']:>9.2f}{fire['headroom_ratio_p90_p10']:>9.2f}")
json.dump(out, open(os.path.join(HERE,"cmapss_d1.json"),"w"), indent=2)
print("\n-> cmapss_d1.json")
