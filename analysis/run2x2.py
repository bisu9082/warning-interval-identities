#!/usr/bin/env python3
import numpy as np, json, sys, time
sys.path.insert(0,"leakage")
import cumfeat as F
from pathlib import Path
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from scipy import stats
OUT=Path("leakage"); N=F.N; y=F.y; dur=F.dur; haz=F.haz; nwin=F.nwin; TABS=F.TABS
K=3; TH=0.6; SEEDS=range(5)

def etimes(i,grid,param):
    T=dur[i]
    if grid=="rel":
        W=param; return np.linspace(T/W,T,W)
    return np.arange(param,T+1e-9,param)

def kidx(i,t):
    k=int(np.searchsorted(TABS[:int(nwin[i])],min(t,dur[i]),side="right"))
    return max(k,0)

def build(grid,param,mode):
    P=[]
    for i in range(N):
        tk=[];D=[];S=[]
        for t in etimes(i,grid,param):
            k=kidx(i,t)
            if k<3: continue
            d,s=F.fvec(i,k,mode); tk.append(t);D.append(d);S.append(s)
        P.append((np.array(tk),np.array(D),np.array(S)))
    Fd=np.array([F.fvec(i,int(nwin[i]),mode)[0] for i in range(N)])
    Fs=np.array([F.fvec(i,int(nwin[i]),mode)[1] for i in range(N)])
    return P,Fd,Fs

def leads(P,Ftr,col,seed):
    ld=np.zeros(N); cal=np.zeros(N,bool)
    for tr,te in StratifiedKFold(4,shuffle=True,random_state=seed).split(Ftr,y):
        sc=StandardScaler().fit(Ftr[tr])
        m=RandomForestClassifier(200,class_weight="balanced",random_state=seed,
                                 n_jobs=-1).fit(sc.transform(Ftr[tr]),y[tr])
        for i in te:
            tk,D,S=P[i]; B=D if col==0 else S
            if len(tk)<K: continue
            pp=m.predict_proba(sc.transform(B))
            ok=(pp.argmax(1)==y[i])&(pp.max(1)>=TH)
            for a in range(len(ok)-K+1):
                if ok[a:a+K].all():
                    ld[i]=max(haz[i]-tk[a],0.0); cal[i]=True; break
    return ld,cal

def cell(grid,param,mode,tag):
    t0=time.time(); P,Fd,Fs=build(grid,param,mode)
    LD=np.zeros((5,N));LS=np.zeros((5,N));cd=[];cs=[]
    for s in SEEDS:
        a,ca=leads(P,Fd,0,s); b,cb=leads(P,Fs,1,s)
        LD[s]=a;LS[s]=b;cd.append(ca.mean());cs.append(cb.mean())
    md=LD.mean(0);ms=LS.mean(0);diff=md-ms
    try: p=float(stats.wilcoxon(md,ms).pvalue)
    except Exception: p=1.0
    rng=np.random.default_rng(7)
    bs=[rng.choice(diff,N,replace=True).mean() for _ in range(2000)]
    return {"cell":tag,"grid":grid,"param":param,"feat":mode,
            "mean_windows":round(float(np.mean([len(p_[0]) for p_ in P])),1),
            "lead_dyn":round(float(md.mean()),1),"lead_sta":round(float(ms.mean()),1),
            "delta":round(float(diff.mean()),1),
            "ci95":[round(float(np.percentile(bs,2.5)),1),round(float(np.percentile(bs,97.5)),1)],
            "p":round(p,4),"cov_dyn":round(float(np.mean(cd)),3),
            "cov_sta":round(float(np.mean(cs)),3),"sec":round(time.time()-t0,1)}

if __name__=="__main__":
    W=37; D=60.0; res=[]
    for g,pm,mo,tag in [("rel",W,"fracT","A leak-both(legacy)"),
                        ("fix",D,"fracT","B feature-leak"),
                        ("rel",W,"sec","C grid-leak"),
                        ("fix",D,"sec","D leak-free")]:
        r=cell(g,pm,mo,tag); res.append(r); print(json.dumps(r)); sys.stdout.flush()
    (OUT/"decomp_2x2.json").write_text(json.dumps(res,indent=2)); print("SAVED")
