#!/usr/bin/env python3
"""Run ONE cell per invocation (staged, avoids timeout). Appends to cells.json"""
import numpy as np, json, sys, time
sys.path.insert(0,"leakage")
import cumfeat2 as F
from pathlib import Path
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from scipy import stats
OUT=Path("leakage"); N=F.N;y=F.y;dur=F.dur;haz=F.haz
K=3;TH=0.6;SEEDS=range(5)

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

def leads(P,Ftr,col,seed):
    ld=np.zeros(N);cal=np.zeros(N,bool)
    for tr,te in StratifiedKFold(4,shuffle=True,random_state=seed).split(Ftr,y):
        sc=StandardScaler().fit(Ftr[tr])
        m=RandomForestClassifier(200,class_weight="balanced",random_state=seed,
                                 n_jobs=-1).fit(sc.transform(Ftr[tr]),y[tr])
        te=[i for i in te if len(P[i][0])>=K]
        if not te: continue
        big=np.vstack([(P[i][1] if col==0 else P[i][2]) for i in te])
        pp=m.predict_proba(sc.transform(big))
        off=0
        for i in te:
            w=len(P[i][0]); q=pp[off:off+w]; off+=w
            ok=(q.argmax(1)==y[i])&(q.max(1)>=TH)
            for a in range(len(ok)-K+1):
                if ok[a:a+K].all():
                    ld[i]=max(haz[i]-P[i][0][a],0.0); cal[i]=True; break
    return ld,cal

def cell(grid,param,resamp,tmode,tag):
    t0=time.time(); P,Fd,Fs=build(grid,param,resamp,tmode)
    LD=np.zeros((5,N));LS=np.zeros((5,N));cd=[];cs=[]
    for s in SEEDS:
        a,ca=leads(P,Fd,0,s); b,cb=leads(P,Fs,1,s)
        LD[s]=a;LS[s]=b;cd.append(ca.mean());cs.append(cb.mean())
    md=LD.mean(0);ms=LS.mean(0);diff=md-ms
    try: p=float(stats.wilcoxon(md,ms).pvalue)
    except Exception: p=1.0
    rng=np.random.default_rng(7)
    bs=[rng.choice(diff,N,replace=True).mean() for _ in range(2000)]
    return {"cell":tag,"resamp":resamp,"feat":tmode,"grid":grid,"param":param,
        "mean_windows":round(float(np.mean([len(p_[0]) for p_ in P])),1),
        "lead_dyn":round(float(md.mean()),1),"lead_sta":round(float(ms.mean()),1),
        "delta":round(float(diff.mean()),1),
        "ci95":[round(float(np.percentile(bs,2.5)),1),round(float(np.percentile(bs,97.5)),1)],
        "p":round(p,4),"cov_dyn":round(float(np.mean(cd)),3),
        "cov_sta":round(float(np.mean(cs)),3),"sec":round(time.time()-t0,1)}

CELLS={
 "L1":("rel",37,"normL","fracT","L1 legacy: normL+fracT+rel"),
 "L2":("fix",60.0,"normL","fracT","L2 normL+fracT+fix"),
 "L3":("rel",37,"normL","sec","L3 normL+sec+rel"),
 "L4":("fix",60.0,"normL","sec","L4 normL+sec+fix"),
 "A1":("rel",37,"absT","fracT","A1 absT+fracT+rel"),
 "A2":("fix",60.0,"absT","fracT","A2 absT+fracT+fix"),
 "A3":("rel",37,"absT","sec","A3 absT+sec+rel"),
 "A4":("fix",60.0,"absT","sec","A4 absT+sec+fix = deployable"),
}
if __name__=="__main__":
    key=sys.argv[1]; r=cell(*CELLS[key])
    f=OUT/"cells.json"; cur=json.loads(f.read_text()) if f.exists() else {}
    cur[key]=r; f.write_text(json.dumps(cur,indent=2))
    print(json.dumps(r))
