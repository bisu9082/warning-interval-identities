#!/usr/bin/env python3
"""Store first-sustained-correct-call times per fire, per seed, per representation.
Estimators are computed afterwards from these, so the alert process is identical
across estimator choices."""
import numpy as np, sys, time
sys.path.insert(0,"leakage")
import cumfeat2 as F
from pathlib import Path
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
OUT=Path("leakage"); N=F.N;y=F.y;dur=F.dur;haz=F.haz
K=3;TH=0.6;NS=5

def etimes(i,grid,param):
    T=dur[i]
    return np.linspace(T/param,T,param) if grid=="rel" else np.arange(param,T+1e-9,param)

def build(grid,param,resamp,tmode):
    P=[]
    for i in range(N):
        tk=[];D=[];S=[]
        for t in etimes(i,grid,param):
            k=F.kidx(i,t,resamp)
            if k<3: continue
            d,s=F.fvec(i,k,resamp,tmode); tk.append(t);D.append(d);S.append(s)
        P.append((np.array(tk),np.array(D),np.array(S)))
    Fd=np.array([F.fvec(i,F.CUM[resamp][i]["n"],resamp,tmode)[0] for i in range(N)])
    Fs=np.array([F.fvec(i,F.CUM[resamp][i]["n"],resamp,tmode)[1] for i in range(N)])
    return P,Fd,Fs

def tcall(P,Ftr,col,seed):
    tc=np.full(N,np.nan)
    for tr,te in StratifiedKFold(4,shuffle=True,random_state=seed).split(Ftr,y):
        sc=StandardScaler().fit(Ftr[tr])
        m=RandomForestClassifier(200,class_weight="balanced",random_state=seed,
                                 n_jobs=-1).fit(sc.transform(Ftr[tr]),y[tr])
        te=[i for i in te if len(P[i][0])>=K]
        if not te: continue
        big=np.vstack([(P[i][1] if col==0 else P[i][2]) for i in te])
        pp=m.predict_proba(sc.transform(big)); off=0
        for i in te:
            w=len(P[i][0]); q=pp[off:off+w]; off+=w
            ok=(q.argmax(1)==y[i])&(q.max(1)>=TH)
            for a in range(len(ok)-K+1):
                if ok[a:a+K].all(): tc[i]=P[i][0][a]; break
    return tc

CELLS={
 "L_fT_rel":("rel",37,"normL","fracT"), "L_fT_fix":("fix",60.0,"normL","fracT"),
 "L_sc_rel":("rel",37,"normL","sec"),   "L_sc_fix":("fix",60.0,"normL","sec"),
 "A_fT_rel":("rel",37,"absT","fracT"),  "A_fT_fix":("fix",60.0,"absT","fracT"),
 "A_sc_rel":("rel",37,"absT","sec"),    "A_sc_fix":("fix",60.0,"absT","sec"),
}
for key in sys.argv[1:]:
    t0=time.time(); g,pm,rs,tm=CELLS[key]
    P,Fd,Fs=build(g,pm,rs,tm)
    TD=np.array([tcall(P,Fd,0,s) for s in range(NS)])
    TS=np.array([tcall(P,Fs,1,s) for s in range(NS)])
    nw=float(np.mean([len(p[0]) for p in P]))
    np.savez(OUT/f"tc_{key}.npz",td=TD,ts=TS,nwin=nw,haz=haz,dur=dur,y=y)
    print(f"{key}  windows={nw:.1f}  calls dyn={np.isfinite(TD).mean():.3f} "
          f"sta={np.isfinite(TS).mean():.3f}  {time.time()-t0:.0f}s"); sys.stdout.flush()
