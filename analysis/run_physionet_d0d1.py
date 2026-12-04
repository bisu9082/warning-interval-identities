#!/usr/bin/env python3
"""D0 / D1 on PhysioNet CinC 2019 training_setA.
headroom = hours of record remaining after the event; this bounds a late
alarm's overshoot, which is the quantity the SCC mechanism needs."""
import sys, os, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scc_diagnostic import d1

root = sys.argv[1]
files = sorted(glob.glob(os.path.join(root, "p*.psv")))
n_rows, onset_lbl = [], []
for fp in files:
    with open(fp, "r") as fh:
        fh.readline()
        lab, k = -1, 0
        for line in fh:
            if not line.strip():
                continue
            if lab < 0 and line.rstrip().rsplit("|", 1)[-1] == "1":
                lab = k
            k += 1
    n_rows.append(k); onset_lbl.append(lab)

n_rows = np.array(n_rows, float); onset_lbl = np.array(onset_lbl, float)
sep = onset_lbl >= 0
onset_clin = onset_lbl + 6.0
hl = (n_rows - onset_lbl)[sep]
hc = (n_rows - onset_clin)[sep]

R = {"n_patients": int(len(files)), "n_sepsis": int(sep.sum()),
     "sepsis_rate": float(sep.mean())}
print(f"환자 {R['n_patients']:,}명 · 패혈증 {R['n_sepsis']:,}명 ({R['sepsis_rate']*100:.2f}%)\n")

print("=== D0  사건 이후에도 기록이 남는가 ===")
for nm, v in (("label turns on", hl), ("clinical onset (+6h)", hc)):
    print(f"  {nm:<24} 사건 후 기록 보유 {(v>0).mean()*100:5.1f}%   "
          f"중앙 {np.median(v[v>0]):.0f} h   최대 {v.max():.0f} h")
R["D0"] = {"frac_post_event_label": float((hl>0).mean()),
           "frac_post_event_clinical": float((hc>0).mean()),
           "median_headroom_h": float(np.median(hc[hc>0])),
           "max_headroom_h": float(hc.max())}

print("\n=== D1  축척의 중후미성 ===")
hdr = f"{'quantity':<40}{'n':>7}{'min':>7}{'max':>7}{'median':>8}{'sd_log':>9}{'max/min':>9}"
print(hdr); print("-"*len(hdr))
cands = {"ICU stay length (all)": n_rows,
         "ICU stay length (sepsis only)": n_rows[sep],
         "headroom after clinical onset": hc[hc>0],
         "time to onset (early-warning room)": onset_clin[sep][onset_clin[sep]>0]}
R["D1"] = {}
for nm, v in cands.items():
    v = np.asarray(v,float); v = v[v>0]
    r = d1(v, nm); R["D1"][nm] = r
    print(f"{nm:<40}{r['n_units']:>7}{r['scale_min']:>7.0f}{r['scale_max']:>7.0f}"
          f"{r['scale_median']:>8.0f}{r['sd_log_scale']:>9.3f}{r['max_over_min']:>9.1f}")
print("-"*len(hdr))
fr = json.load(open(os.path.join(HERE,"fire_scale_revisit.json")))["T - t_haz  (reaching FED only)"]
print(f"{'[FIRE] T - t_haz headroom':<40}{fr['n_units']:>7}{fr['scale_min']:>7.0f}"
      f"{fr['scale_max']:>7.0f}{fr['scale_median']:>8.0f}{fr['sd_log_scale']:>9.3f}{fr['max_over_min']:>9.1f}")
R["fire_reference_headroom"] = fr
json.dump(R, open(os.path.join(HERE,"physionet_d0d1.json"),"w"), indent=2)
print("\n-> physionet_d0d1.json")
