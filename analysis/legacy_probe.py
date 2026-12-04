#!/usr/bin/env python3
"""Exact legacy h2, instrumented: clipped vs unclipped, coverage, call times."""
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from scipy import stats
L=301;GRID=np.linspace(0,1,L);T_STEP=1.0/(L-1)
X=np.load("Step4/X.npy");y=np.load("Step4/y.npy");dur=np.load("Step4/dur.npy")
grid_idx=np.array(range(5,L,8));K=3
def fed_time_sec(s,d):
    co=s[2];dt=(d/(L-1))/60.0
    fed=np.cumsum(co*1e6/35000.0)*dt
    i=np.where(fed>=1.0)[0]
    return GRID[i[0]]*d if i.size else d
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
out={}
for kind,ff in (("static",fs),("dynamic",fd)):
    lead=np.zeros(len(y));called=np.zeros(len(y),bool);tcall=np.full(len(y),np.nan)
    for tr,te in StratifiedKFold(4,shuffle=True,random_state=0).split(X,y):
        Ftr=np.array([ff(X[i],L-1) for i in tr]);sc=StandardScaler().fit(Ftr)
        m=RandomForestClassifier(n_estimators=80,class_weight="balanced",
                                 random_state=0,n_jobs=-1).fit(sc.transform(Ftr),y[tr])
        B=np.array([[ff(X[i],ti) for ti in grid_idx] for i in te])
        nte,ng,nf=B.shape
        P=m.predict_proba(sc.transform(B.reshape(-1,nf))).reshape(nte,ng,-1)
        for j,i in enumerate(te):
            th=fed_time_sec(X[i],dur[i]);ta=th
            ok=(P[j].argmax(1)==y[i])&(P[j].max(1)>=0.6)
            for a in range(len(ok)-K+1):
                if ok[a:a+K].all():
                    ta=GRID[grid_idx[a]]*dur[i];called[i]=True;tcall[i]=ta;break
            lead[i]=th-ta
    out[kind]=dict(lead=lead,called=called,tcall=tcall)
ls=out["static"]["lead"];ld=out["dynamic"]["lead"]
clip=lambda v:np.maximum(v,0.0)
print("UNCLIPPED  static %.1f  dynamic %.1f  delta %+.1f  p=%.4f"%(
  ls.mean(),ld.mean(),(ld-ls).mean(),stats.wilcoxon(ld,ls).pvalue))
print("CLIPPED>=0 static %.1f  dynamic %.1f  delta %+.1f  p=%.4f"%(
  clip(ls).mean(),clip(ld).mean(),(clip(ld)-clip(ls)).mean(),
  stats.wilcoxon(clip(ld),clip(ls)).pvalue))
for k in("static","dynamic"):
    v=out[k];L_=v["lead"]
    print("%-8s coverage %.3f  neg-lead fires %d  min %.0f  median(called) %.0f"%(
      k,v["called"].mean(),int((L_<0).sum()),L_.min(),
      np.median(L_[v["called"]]) if v["called"].any() else 0))
np.savez("leakage/legacy_probe.npz",ls=ls,ld=ld,
         cs=out["static"]["called"],cd=out["dynamic"]["called"])
