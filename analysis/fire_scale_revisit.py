#!/usr/bin/env python3
"""화재 코퍼스에서 '결정 시점 이후 남은 시간'을 축척으로 다시 본다.
overshoot 상한은 T가 아니라 T - t_haz 이고, 조기 경보 여지의 상한은 t_haz 다."""
import os,sys,json
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from scc_diagnostic import d1
z=np.load("/sessions/hopeful-clever-ride/mnt/claude_research/firenose2/leakage/abs_arrays.npz",allow_pickle=True)
dur=z["dur"].astype(float); haz=z["t_haz"].astype(float); reach=z["fed_reached"].astype(bool)
cands={
 "T  (event duration)": dur,
 "T - t_haz  (overshoot headroom, all)": dur-haz,
 "T - t_haz  (reaching FED only)": (dur-haz)[reach],
 "t_haz  (early-warning headroom, reaching)": haz[reach],
}
out={}
hdr=f"{'quantity':<42}{'n':>5}{'min':>8}{'max':>8}{'median':>9}{'sd_log':>9}{'max/min':>9}"
print(hdr); print("-"*len(hdr))
for nm,v in cands.items():
    vv=np.asarray(v,float); vv=vv[vv>0]
    r=d1(vv,nm); out[nm]=r
    print(f"{nm:<42}{r['n_units']:>5}{r['scale_min']:>8.0f}{r['scale_max']:>8.0f}"
          f"{r['scale_median']:>9.0f}{r['sd_log_scale']:>9.3f}{r['max_over_min']:>9.1f}")
print("-"*len(hdr))
c=json.load(open(os.path.join(HERE,"cmapss_alt_scales.json")))
for k in ("FD001 true RUL at truncation","FD004 true RUL at truncation"):
    r=c[k]; print(f"{'[C-MAPSS] '+k:<42}{r['n_units']:>5}{r['scale_min']:>8.0f}{r['scale_max']:>8.0f}"
          f"{r['scale_median']:>9.0f}{r['sd_log_scale']:>9.3f}{r['max_over_min']:>9.1f}")
json.dump(out,open(os.path.join(HERE,"fire_scale_revisit.json"),"w"),indent=2)
print("\n-> fire_scale_revisit.json")
