#!/usr/bin/env python3
"""Cumulative (running) features in SECONDS, computed once per fire.
Scaling to the leaky 'fracT' mode is a pure rescale:
  tp, cross, integrals : divide by T      rise, ratio-rise : multiply by T
  mean, std, max, ratio-max : unchanged
"""
import numpy as np
from pathlib import Path
OUT=Path("leakage"); z=np.load(OUT/"abs_arrays.npz",allow_pickle=True)
Xa=z["Xabs"]; y=z["y"]; dur=z["dur"]; haz=z["t_haz"]; nwin=z["nwin"]; TABS=z["TABS"]
N=len(y)

def runstats(x,ts):
    n=len(x); k=np.arange(1,n+1)
    rmax=np.maximum.accumulate(x)
    ii=np.where(x>=rmax,np.arange(n),0); am=np.maximum.accumulate(ii)
    tp=ts[am]
    cs=np.cumsum(x); mean=cs/k
    cs2=np.cumsum(x*x); var=np.maximum(cs2/k-mean**2,0.0); std=np.sqrt(var)
    d=np.diff(x)/np.maximum(np.diff(ts),1e-12)
    rise=np.concatenate([[0.0],np.maximum.accumulate(d)]) if n>1 else np.zeros(n)
    tr=np.concatenate([[0.0],np.cumsum(0.5*(x[1:]+x[:-1])*np.diff(ts))])
    return tp,rise,mean,std,rmax,tr

CUM=[]
for i in range(N):
    n=int(nwin[i]); ts=TABS[:n].astype(np.float64); v=Xa[i,:,:n].astype(np.float64)
    per=[runstats(v[c],ts) for c in range(4)]
    co2=v[1]; co=v[2]; r=co/(co2+1e-9)
    rtp,rrise,_,_,rmax_r,_=runstats(r,ts)
    cross=np.where(co>co2)[0]
    c0=ts[cross[0]] if cross.size else ts[-1]
    crossv=np.where(np.arange(n)>=(cross[0] if cross.size else n),c0,ts[-1])
    CUM.append({"ts":ts.astype(np.float32),
                "tp":np.array([p[0] for p in per],dtype=np.float32),
                "rise":np.array([p[1] for p in per],dtype=np.float32),
                "mean":np.array([p[2] for p in per],dtype=np.float32),
                "std":np.array([p[3] for p in per],dtype=np.float32),
                "max":np.array([p[4] for p in per],dtype=np.float32),
                "tr":np.array([p[5] for p in per],dtype=np.float32),
                "cross":crossv.astype(np.float32),
                "rmax":rmax_r.astype(np.float32),"rrise":rrise.astype(np.float32)})

def fvec(i,k,mode):
    """k = number of samples used (1..nwin). returns (dyn23, sta7)"""
    C=CUM[i]; j=k-1; T=dur[i]
    a=1.0 if mode=="sec" else 1.0/T      # divide-by-T quantities
    b=1.0 if mode=="sec" else T          # multiply-by-T quantities
    tp=C["tp"][:,j]*a; rise=C["rise"][:,j]*b
    mn=C["mean"][:,j]; sd=C["std"][:,j]; mx=C["max"][:,j]
    dyn=np.empty(23)
    for c in range(4):
        dyn[5*c:5*c+5]=[tp[c],rise[c],mn[c],sd[c],mx[c]]
    dyn[20]=C["cross"][j]*a; dyn[21]=C["rmax"][j]; dyn[22]=C["rrise"][j]*b
    sta=np.array([mx[0],mx[1],C["tr"][2,j]*a,C["tr"][1,j]*a,
                  mx[2]/(mx[1]+1e-9),mx[2],mx[3]])
    return dyn,sta
