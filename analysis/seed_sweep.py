#!/usr/bin/env python3
"""Exact legacy h2 configuration, swept over 10 split/model seeds."""
import numpy as np, json
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from scipy import stats
L=301;GRID=np.linspace(0,1,L);T_STEP=1.0/(L-1)
X=np.load("Step4/X.npy");y=np.load("Step4/y.npy");dur=np.load("Step4/dur.npy")
gi=np.array(range(5,L,8));K=3
def fed(s,d):
    co=s[2];dt=(d/(L-1))/60.0;f=np.cumsum(co*1e6/35000.0)*dt
    i=np.where(f>=1.0)[0];return GRID[i[0]]*d if i.size else d
HAZ=np.array([fed(X[i],dur[i]) for i in range(len(y))])
def fs(s,ti):
    hrr,co2,co,smk=s[:,:ti+1]
    return [hrr.max(),co2.max(),np.trapz(co,dx=T_STEP),np.trapz(co2,dx=T_STEP),
            co.max()/(co2.max()+1e-9),co.max(),smk.max()]
def fd(s,ti):
    g=GRID[:ti+1];row=[]
    for v in s[:,:ti+1]:
        tp=g[int(np.argmax(v))] if v.max()>0 else 0.0
        rise=(np.diff(v)/T_STEP).max() if v.shape[0]>1 else 0.0
        row+=[tp,rise,v.mean(),v.std(),v.max()]
    return row
res=[]
for seed in range(10):
    out={}
    for kind,ff in (("static",fs),("dynamic",fd)):
        lead=np.zeros(len(y))
        for tr,te in StratifiedKFold(4,shuffle=True,random_state=seed).split(X,y):
            Ftr=np.array([ff(X[i],L-1) for i in tr]);sc=StandardScaler().fit(Ftr)
            m=RandomForestClassifier(n_estimators=80,class_weight="balanced",
                                     random_state=seed,n_jobs=-1).fit(sc.transform(Ftr),y[tr])
            B=np.array([[ff(X[i],t) for t in gi] for i in te])
            n_,g_,f_=B.shape
            P=m.predict_proba(sc.transform(B.reshape(-1,f_))).reshape(n_,g_,-1)
            for j,i in enumerate(te):
                th=HAZ[i];ta=th
                ok=(P[j].argmax(1)==y[i])&(P[j].max(1)>=0.6)
                for a in range(len(ok)-K+1):
                    if ok[a:a+K].all(): ta=GRID[gi[a]]*dur[i];break
                lead[i]=th-ta
        out[kind]=lead
    d=out["dynamic"]-out["static"]
    p=float(stats.wilcoxon(out["dynamic"],out["static"]).pvalue)
    res.append({"seed":seed,"delta":round(float(d.mean()),1),"p":round(p,4),
                "sta":round(float(out["static"].mean()),1),
                "dyn":round(float(out["dynamic"].mean()),1)})
    print(res[-1],flush=True)
D=np.array([r["delta"] for r in res]);P=np.array([r["p"] for r in res])
summ={"per_seed":res,"delta_mean":round(float(D.mean()),1),"delta_sd":round(float(D.std(ddof=1)),1),
      "delta_min":float(D.min()),"delta_max":float(D.max()),
      "seeds_p_below_05":int((P<0.05).sum()),"n_seeds":len(res)}
open("leakage/seed_sweep.json","w").write(json.dumps(summ,indent=2))
print(json.dumps({k:v for k,v in summ.items() if k!="per_seed"},indent=1))
