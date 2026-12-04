#!/usr/bin/env python3
"""Estimator x factor analysis. Same alert process, four lead-time estimators."""
import numpy as np, json, itertools
from pathlib import Path
from scipy import stats
OUT=Path("leakage")
KEYS=["L_fT_rel","L_fT_fix","L_sc_rel","L_sc_fix",
      "A_fT_rel","A_fT_fix","A_sc_rel","A_sc_fix"]
LAB={"L":"normL(legacy resample)","A":"absT(leak-free)",
     "fT":"fracT(t/T)","sc":"sec(elapsed)","rel":"relative grid","fix":"fixed 60 s"}

def per_fire_lead(tc,haz,clip):
    lead=np.where(np.isfinite(tc),haz-tc,0.0)
    return np.maximum(lead,0.0) if clip else lead

rows=[]
for k in KEYS:
    z=np.load(OUT/f"tc_{k}.npz"); td,ts,haz=z["td"],z["ts"],z["haz"]
    r,f,g=k.split("_")
    rec={"key":k,"resamp":LAB[r],"feat":LAB[f],"grid":LAB[g]}
    for name,clip in (("E1_unclipped",False),("E2_clipped",True)):
        D=np.mean([per_fire_lead(td[s],haz,clip) for s in range(5)],axis=0)
        S=np.mean([per_fire_lead(ts[s],haz,clip) for s in range(5)],axis=0)
        d=D-S
        try: p=float(stats.wilcoxon(D,S).pvalue)
        except Exception: p=1.0
        rng=np.random.default_rng(7)
        bs=[rng.choice(d,len(d),replace=True).mean() for _ in range(2000)]
        rec[name]={"dyn":round(float(D.mean()),1),"sta":round(float(S.mean()),1),
                   "delta":round(float(d.mean()),1),"p":round(p,4),
                   "ci":[round(float(np.percentile(bs,2.5)),1),
                         round(float(np.percentile(bs,97.5)),1)]}
    for name,fn in (("E3_cond_mean",np.mean),("E4_cond_median",np.median)):
        dv=[];sv=[];wd=[];ws=[]
        for s in range(5):
            for arr,acc,wacc in ((td[s],dv,wd),(ts[s],sv,ws)):
                w=np.isfinite(arr)&(arr<haz)
                acc.append(fn(haz[w]-arr[w]) if w.any() else np.nan)
                wacc.append(w.mean())
        rec[name]={"dyn":round(float(np.nanmean(dv)),1),"sta":round(float(np.nanmean(sv)),1),
                   "delta":round(float(np.nanmean(dv)-np.nanmean(sv)),1),
                   "win_dyn":round(float(np.mean(wd)),3),"win_sta":round(float(np.mean(ws)),3)}
    rows.append(rec)

# main effects on delta, per estimator
eff={}
for est in ["E1_unclipped","E2_clipped","E3_cond_mean","E4_cond_median"]:
    e={}
    for fac,a,b in (("resample","L","A"),("feature","fT","sc"),("grid","rel","fix")):
        pos=[r[est]["delta"] for r in rows if r["key"].split("_")[{"resample":0,"feature":1,"grid":2}[fac]]==a]
        neg=[r[est]["delta"] for r in rows if r["key"].split("_")[{"resample":0,"feature":1,"grid":2}[fac]]==b]
        e[fac]=round(float(np.mean(pos)-np.mean(neg)),1)
    e["range"]=round(float(max(r[est]["delta"] for r in rows)-min(r[est]["delta"] for r in rows)),1)
    e["mean_delta"]=round(float(np.mean([r[est]["delta"] for r in rows])),1)
    eff[est]=e
est_eff=round(float(np.mean([r["E1_unclipped"]["delta"] for r in rows])
                   -np.mean([r["E2_clipped"]["delta"] for r in rows])),1)
res={"cells":rows,"main_effects_on_delta":eff,"estimator_effect_E1_minus_E2":est_eff}
(OUT/"factorial_results.json").write_text(json.dumps(res,indent=2))

print("cell                         E1 unclip      E2 clip       E3 cond   E4 med")
for r in rows:
    print("%-28s %+7.1f(p%.3f) %+7.1f(p%.3f) %+7.1f %+7.1f"%(
      r["key"],r["E1_unclipped"]["delta"],r["E1_unclipped"]["p"],
      r["E2_clipped"]["delta"],r["E2_clipped"]["p"],
      r["E3_cond_mean"]["delta"],r["E4_cond_median"]["delta"]))
print()
print("MAIN EFFECTS on delta (positive = that choice inflates dynamic advantage)")
print("  estimator  unclipped vs clipped : %+.1f s"%est_eff)
for est,e in eff.items():
    print("  %-14s resample(normL-absT) %+6.1f | feature(fracT-sec) %+6.1f | grid(rel-fix) %+6.1f | spread %5.1f | mean %+6.1f"%(
      est,e["resample"],e["feature"],e["grid"],e["range"],e["mean_delta"]))
