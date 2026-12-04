#!/usr/bin/env python3
"""A-reduced: 2x2 decomposition of the lead-time inflation.
Factors
  FEAT : 'fracT' (time axis divided by eventual duration T  -> look-ahead leak)
         'sec'   (elapsed seconds only                      -> leak free)
  GRID : 'rel'   (evaluation at fixed FRACTIONS of T        -> look-ahead leak)
         'fix'   (evaluation every DELTA seconds, no cap    -> leak free)
Alert rule identical in all cells: sustained K=3 windows with predicted==true and conf>=TH.
Lead = t_haz - t_alert, 0 if no sustained correct call. t_haz from native record (label).
"""
import numpy as np, json, sys
from pathlib import Path
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from scipy import stats

OUT=Path("leakage"); z=np.load(OUT/"abs_arrays.npz",allow_pickle=True)
Xa=z["Xabs"]; y=z["y"]; dur=z["dur"]; haz=z["t_haz"]; nwin=z["nwin"]; TABS=z["TABS"]
N=len(y); K=3; TH=0.6; SEEDS=range(5)

def eval_times(i,grid,param):
    T=dur[i]
    if grid=="rel":
        W=param
        f=np.linspace(1.0/W,1.0,W)
        return f*T
    else:
        d=param
        return np.arange(d,T+1e-9,d)

def prefix_idx(t):           # index into TABS such that TABS[:k] <= t
    return int(np.searchsorted(TABS,t,side="right"))

def feats(i,k,mode):
    """features from the first k absolute samples of fire i"""
    v=Xa[i,:,:k]; ts=TABS[:k]
    T=dur[i]
    tt=ts if mode=="sec" else ts/T          # <-- the leak switch
    dt=np.diff(tt)
    dyn=[]; sta=[]
    for c in range(4):
        x=v[c]
        tp=tt[int(np.argmax(x))] if x.max()>0 else 0.0
        rise=(np.diff(x)/np.maximum(dt,1e-12)).max() if len(x)>1 else 0.0
        dyn+=[tp,rise,x.mean(),x.std(),x.max()]
    hrr,co2,co,smk=v
    sta=[hrr.max(),co2.max(),np.trapz(co,x=tt),np.trapz(co2,x=tt),
         co.max()/(co2.max()+1e-9),co.max(),smk.max()]
    r=co/(co2+1e-9); cr=np.where(co>co2)[0]
    dyn+=[tt[cr[0]] if cr.size else tt[-1], r.max(),
          (np.diff(r)/np.maximum(dt,1e-12)).max() if len(r)>1 else 0.0]
    return np.array(dyn),np.array(sta)

def build(grid,param,mode):
    """returns per-fire list of (times, Fdyn, Fsta) and full-record features for training"""
    P=[]
    for i in range(N):
        te=eval_times(i,grid,param)
        rows_d=[];rows_s=[];tk=[]
        for t in te:
            k=prefix_idx(min(t,dur[i]))
            if k<3: continue
            k=min(k,int(nwin[i]))
            if k<3: continue
            d,s=feats(i,k,mode); rows_d.append(d); rows_s.append(s); tk.append(t)
        P.append((np.array(tk),np.array(rows_d),np.array(rows_s)))
    Fd=np.array([feats(i,int(nwin[i]),mode)[0] for i in range(N)])
    Fs=np.array([feats(i,int(nwin[i]),mode)[1] for i in range(N)])
    return P,Fd,Fs

def leads(P,F,col,seed):
    """train on full-record features F, stream over P[i][col]"""
    ld=np.zeros(N); called=np.zeros(N,bool)
    for tr,te in StratifiedKFold(4,shuffle=True,random_state=seed).split(F,y):
        sc=StandardScaler().fit(F[tr])
        m=RandomForestClassifier(200,class_weight="balanced",random_state=seed,
                                 n_jobs=-1).fit(sc.transform(F[tr]),y[tr])
        for i in te:
            tk,Fdy,Fst=P[i]; B=(Fdy if col==0 else Fst)
            if len(tk)<K: continue
            pp=m.predict_proba(sc.transform(B))
            ok=(pp.argmax(1)==y[i])&(pp.max(1)>=TH)
            for a in range(len(ok)-K+1):
                if ok[a:a+K].all():
                    ld[i]=max(haz[i]-tk[a],0.0); called[i]=True; break
    return ld,called

def cell(grid,param,mode,tag):
    Pd,Fd,_=build(grid,param,mode)
    Ps,_,Fs=build(grid,param,mode)
    LD=np.zeros((5,N)); LS=np.zeros((5,N)); cd=[];cs=[]
    for s in SEEDS:
        a,ca=leads(Pd,Fd,0,s); b,cb=leads(Ps,Fs,1,s)
        LD[s]=a; LS[s]=b; cd.append(ca.mean()); cs.append(cb.mean())
    md=LD.mean(0); ms=LS.mean(0); diff=md-ms
    try: p=float(stats.wilcoxon(md,ms).pvalue)
    except Exception: p=1.0
    rng=np.random.default_rng(7)
    bs=[rng.choice(diff,N,replace=True).mean() for _ in range(2000)]
    nw=float(np.mean([len(P[0]) for P in Pd]))
    return {"cell":tag,"grid":grid,"param":param,"feat":mode,
            "mean_windows":round(nw,1),
            "lead_dyn":round(float(md.mean()),1),"lead_sta":round(float(ms.mean()),1),
            "delta":round(float(diff.mean()),1),
            "ci95":[round(float(np.percentile(bs,2.5)),1),round(float(np.percentile(bs,97.5)),1)],
            "p":round(p,4),
            "cov_dyn":round(float(np.mean(cd)),3),"cov_sta":round(float(np.mean(cs)),3)}

if __name__=="__main__":
    W=37; DELTA=60.0
    res=[]
    res.append(cell("rel",W,"fracT","A leaky-both (legacy)"))
    print(json.dumps(res[-1])); sys.stdout.flush()
    res.append(cell("fix",DELTA,"fracT","B feature-leak only"))
    print(json.dumps(res[-1])); sys.stdout.flush()
    res.append(cell("rel",W,"sec","C grid-leak only"))
    print(json.dumps(res[-1])); sys.stdout.flush()
    res.append(cell("fix",DELTA,"sec","D leak-free (deployable)"))
    print(json.dumps(res[-1])); sys.stdout.flush()
    (OUT/"decomp_2x2.json").write_text(json.dumps(res,indent=2))
    print("SAVED")
