#!/usr/bin/env python3
"""엔진 수명 말고, 평가에서 실제로 축척 역할을 할 수 있는 다른 양들도 확인한다.
 (1) test set 절단 시점의 참 RUL 분포
 (2) test set 관측 길이 분포"""
import sys, os, json
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from scc_diagnostic import d1
root=sys.argv[1]; out={}
hdr=f"{'quantity':<34}{'n':>5}{'min':>7}{'max':>7}{'median':>8}{'sd_log':>9}{'max/min':>9}"
print(hdr); print("-"*len(hdr))
for fd in ("FD001","FD002","FD003","FD004"):
    rul=np.loadtxt(os.path.join(root,f"RUL_{fd}.txt")).astype(float)
    u=np.loadtxt(os.path.join(root,f"test_{fd}.txt"),usecols=(0,)).astype(int)
    _,obs=np.unique(u,return_counts=True); obs=obs.astype(float)
    for nm,v in ((f"{fd} true RUL at truncation",rul),(f"{fd} observed length",obs)):
        vv=v[v>0]
        r=d1(vv,nm); out[nm]=r
        print(f"{nm:<34}{r['n_units']:>5}{r['scale_min']:>7.0f}{r['scale_max']:>7.0f}"
              f"{r['scale_median']:>8.0f}{r['sd_log_scale']:>9.3f}{r['max_over_min']:>9.2f}")
json.dump(out,open(os.path.join(HERE,"cmapss_alt_scales.json"),"w"),indent=2)
print("\n-> cmapss_alt_scales.json")
