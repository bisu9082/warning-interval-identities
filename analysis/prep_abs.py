#!/usr/bin/env python3
"""A-reduced STEP1: build leak-free absolute-time arrays from raw NIST FCD CSVs.
Outputs: leakage/abs_arrays.npz
  Xabs [n,4,NT]  absolute-time grid, 10 s steps, 0..3600 s (padded; nwin = valid pts)
  Xnorm[n,4,301] duration-normalized grid (reproduces legacy preprocessing)
  dur, y, t_haz, fed_reached
t_haz is computed ONCE from the native-resolution record (ground-truth event time,
legitimate to use the full record for a label).
"""
import numpy as np, pandas as pd, json
from pathlib import Path
ROOT=Path("."); DATA=ROOT/"data"/"raw"/"nist_fcd"; OUT=ROOT/"leakage"
CLASS_DIRS={0:"C1_wood",1:"C2_polymer",2:"C3_textile",3:"C4_composite"}
CH=["HRR","CO2","CO","Smoke"]
L=301; GRIDN=np.linspace(0,1,L)
DT=10.0; TMAX=15600.0
TABS=np.arange(DT,TMAX+DT,DT)          # 60 .. 3600? no: 10..3600
NT=len(TABS)

def _col(df,*keys):
    for c in df.columns:
        cl=c.lower()
        if all(k in cl for k in keys): return c
    return None

def parse(fp):
    try: df=pd.read_csv(fp)
    except Exception: return None
    tcol=_col(df,"time")
    if tcol is None: return None
    t=pd.to_numeric(df[tcol],errors="coerce").values
    hrr=_col(df,"heat","release"); co2=_col(df,"co2"); co=_col(df,"co","vol")
    smk=_col(df,"ksmoke") or _col(df,"smoke")
    def grab(c):
        if c is None: return None
        return pd.to_numeric(df[c],errors="coerce").values
    raw={"HRR":grab(hrr),"CO2":grab(co2),"CO":grab(co),"Smoke":grab(smk)}
    m=~np.isnan(t); t=t[m]
    if t.size<5: return None
    keep=t>=0
    if keep.sum()<5: keep=np.ones(len(t),bool)
    tk=t[keep]; T=float(tk.max()-tk.min())
    if T<=0: return None
    ts=tk-tk.min()
    vals={}
    for ch in CH:
        v=raw[ch]
        if v is None: vals[ch]=None; continue
        vals[ch]=np.nan_to_num(np.clip(np.asarray(v,float)[m][keep],0,None))
    return ts,vals,T

def fed_from_native(ts,vals,T):
    """FED(CO) on native sampling. returns (t_haz_sec, reached)"""
    co=vals["CO"]
    if co is None: return T,False
    dt_min=np.diff(ts,prepend=ts[0])/60.0
    fed=np.cumsum(co*1e6/35000.0*dt_min)
    idx=np.where(fed>=1.0)[0]
    if idx.size: return float(ts[idx[0]]),True
    return float(T),False

Xa=[];Xn=[];ys=[];durs=[];haz=[];reach=[];nwin=[];names=[]
for lab,d in CLASS_DIRS.items():
    for fp in sorted((DATA/d).glob("*.csv")):
        r=parse(fp)
        if r is None: continue
        ts,vals,T=r
        th,rc=fed_from_native(ts,vals,T)
        a=np.zeros((4,NT)); n_valid=int(np.sum(TABS<=T))
        for k,ch in enumerate(CH):
            v=vals[ch]
            if v is None: continue
            a[k,:n_valid]=np.interp(TABS[:n_valid],ts,v,left=v[0],right=v[-1])
        nb=np.zeros((4,L)); tn=ts/T
        for k,ch in enumerate(CH):
            v=vals[ch]
            if v is None: continue
            nb[k]=np.interp(GRIDN,tn,v,left=v[0],right=v[-1])
        Xa.append(a);Xn.append(nb);ys.append(lab);durs.append(T)
        haz.append(th);reach.append(rc);nwin.append(n_valid);names.append(fp.name)
Xa=np.array(Xa);Xn=np.array(Xn);ys=np.array(ys);durs=np.array(durs)
haz=np.array(haz);reach=np.array(reach);nwin=np.array(nwin)
np.savez(OUT/"abs_arrays.npz",Xabs=Xa,Xnorm=Xn,y=ys,dur=durs,t_haz=haz,
         fed_reached=reach,nwin=nwin,TABS=TABS,names=np.array(names))
cc={c:int((ys==k).sum()) for k,c in enumerate(["Wood","Polymer","Textile","Composite"])}
print(json.dumps({"n":int(len(ys)),"class_counts":cc,
  "dur_min":float(durs.min()),"dur_med":float(np.median(durs)),"dur_max":float(durs.max()),
  "fed_reach_rate":round(float(reach.mean()),3),
  "t_haz_med":round(float(np.median(haz)),0),
  "nwin_min":int(nwin.min()),"nwin_med":int(np.median(nwin)),"nwin_max":int(nwin.max())},indent=1))
