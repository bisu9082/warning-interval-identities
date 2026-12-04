#!/usr/bin/env python3
"""Cumulative features for TWO resampling schemes.
 RESAMP 'absT' : absolute 10 s grid (sample spacing independent of T)  -> leak free
 RESAMP 'normL': L=301 points spanning [0,T] (spacing = T/300)         -> legacy, leaks T
Time-axis mode is a pure rescale applied at lookup (see fvec)."""
import numpy as np
from pathlib import Path
OUT=Path("leakage"); z=np.load(OUT/"abs_arrays.npz",allow_pickle=True)
Xa=z["Xabs"]; Xn=z["Xnorm"]; y=z["y"]; dur=z["dur"]; haz=z["t_haz"]
nwin=z["nwin"]; TABS=z["TABS"]; N=len(y); L=301; GRIDN=np.linspace(0,1,L)

def runstats(x,ts):
    n=len(x); k=np.arange(1,n+1)
    rmax=np.maximum.accumulate(x)
    ii=np.where(x>=rmax,np.arange(n),0); am=np.maximum.accumulate(ii)
    cs=np.cumsum(x); mean=cs/k
    cs2=np.cumsum(x*x); std=np.sqrt(np.maximum(cs2/k-mean**2,0.0))
    if n>1:
        d=np.diff(x)/np.maximum(np.diff(ts),1e-12)
        rise=np.concatenate([[0.0],np.maximum.accumulate(d)])
        tr=np.concatenate([[0.0],np.cumsum(0.5*(x[1:]+x[:-1])*np.diff(ts))])
    else:
        rise=np.zeros(n); tr=np.zeros(n)
    return ts[am],rise,mean,std,rmax,tr

def build_cum(mode):
    C=[]
    for i in range(N):
        if mode=="absT":
            n=int(nwin[i]); ts=TABS[:n].astype(float); v=Xa[i,:,:n].astype(float)
        else:
            n=L; ts=GRIDN*dur[i]; v=Xn[i].astype(float)
        per=[runstats(v[c],ts) for c in range(4)]
        co2=v[1]; co=v[2]; r=co/(co2+1e-9)
        _,rrise,_,_,rmaxr,_=runstats(r,ts)
        cr=np.where(co>co2)[0]
        c0=ts[cr[0]] if cr.size else ts[-1]
        crossv=np.where(np.arange(n)>=(cr[0] if cr.size else n),c0,ts[-1])
        C.append({"ts":ts,"n":n,
            "tp":np.array([p[0] for p in per]),"rise":np.array([p[1] for p in per]),
            "mean":np.array([p[2] for p in per]),"std":np.array([p[3] for p in per]),
            "max":np.array([p[4] for p in per]),"tr":np.array([p[5] for p in per]),
            "cross":crossv,"rmax":rmaxr,"rrise":rrise})
    return C

CUM={"absT":build_cum("absT"),"normL":build_cum("normL")}

def fvec(i,k,resamp,tmode):
    C=CUM[resamp][i]; j=min(k,C["n"])-1; T=dur[i]
    a=1.0 if tmode=="sec" else 1.0/T
    b=1.0 if tmode=="sec" else T
    tp=C["tp"][:,j]*a; rise=C["rise"][:,j]*b
    mn=C["mean"][:,j]; sd=C["std"][:,j]; mx=C["max"][:,j]
    dyn=np.empty(23)
    for c in range(4): dyn[5*c:5*c+5]=[tp[c],rise[c],mn[c],sd[c],mx[c]]
    dyn[20]=C["cross"][j]*a; dyn[21]=C["rmax"][j]; dyn[22]=C["rrise"][j]*b
    sta=np.array([mx[0],mx[1],C["tr"][2,j]*a,C["tr"][1,j]*a,
                  mx[2]/(mx[1]+1e-9),mx[2],mx[3]])
    return dyn,sta

def kidx(i,t,resamp):
    C=CUM[resamp][i]
    return int(np.searchsorted(C["ts"],min(t,dur[i]),side="right"))
