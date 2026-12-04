#!/usr/bin/env python3
"""Monte Carlo: when does the unbounded lead estimator misreport the true advantage?
Ground truth is set by construction, so any measured difference is attributable.

Event i: duration T ~ lognormal(median M, sigma).  hazard time t_haz = rho*T, rho~U(.2,.8)
Detector X: probability of an EARLY call falls with duration (length coupling beta)
    p_early(T) = sigmoid(a_X - beta*(logT - logM))
  early  -> t_call = t_haz - Exp(lambda_X) truncated to [0, t_haz]
  else   -> with prob c a LATE call at t_haz + U*(T - t_haz);  else no call
TRUE advantage (conditional early lead) = lambda_B - lambda_A, fixed and known.
"""
import numpy as np, json
from pathlib import Path
OUT=Path("leakage")

def sim(n,sigma,beta,lamA,lamB,aA,aB,c,M=2000.0,rng=None):
    rng=rng or np.random.default_rng(0)
    T=M*np.exp(rng.normal(0,sigma,n))
    th=T*rng.uniform(0.2,0.8,n)
    res={}
    for tag,lam,a in (("A",lamA,aA),("B",lamB,aB)):
        pe=1/(1+np.exp(-(a-beta*(np.log(T)-np.log(M)))))
        early=rng.random(n)<pe
        tc=np.full(n,np.nan)
        e=rng.exponential(lam,n); e=np.minimum(e,th*0.95)
        tc[early]=th[early]-e[early]
        rest=~early
        late=rest&(rng.random(n)<c)
        tc[late]=th[late]+rng.uniform(0,1,late.sum().astype(int) if False else n)[late]*(T[late]-th[late])
        res[tag]=tc
    return T,th,res

def estimators(tc,th):
    raw=np.where(np.isfinite(tc),th-tc,0.0)
    E1=raw.mean(); E2=np.maximum(raw,0).mean()
    w=np.isfinite(tc)&(tc<th)
    E3=(th[w]-tc[w]).mean() if w.any() else np.nan
    return E1,E2,E3,float(w.mean()),float((np.isfinite(tc)&(tc>=th)).mean())

def run(sigma,beta,n=4000,reps=20,lamA=300.,lamB=300.,aA=0.4,aB=0.2,c=0.45):
    acc={k:[] for k in("d1","d2","d3","qA","qB")}
    for r in range(reps):
        rng=np.random.default_rng(1000+r)
        T,th,R=sim(n,sigma,beta,lamA,lamB,aA,aB,c,rng=rng)
        a=estimators(R["A"],th); b=estimators(R["B"],th)
        acc["d1"].append(b[0]-a[0]); acc["d2"].append(b[1]-a[1]); acc["d3"].append(b[2]-a[2])
        acc["qA"].append(a[4]); acc["qB"].append(b[4])
    return {k:float(np.mean(v)) for k,v in acc.items()}

if __name__=="__main__":
    dur=np.load("Step4/dur.npy"); sig_real=float(np.std(np.log(dur),ddof=1))
    print("real-data sigma of log duration = %.2f"%sig_real)
    TRUE=0.0   # lamA == lamB  -> true conditional advantage is zero
    print("\nTRUE conditional advantage = %.0f s (lambda_A = lambda_B)"%TRUE)
    print("\n[sweep 1] duration dispersion sigma, length coupling beta=0.8")
    s1=[]
    for sg in [0.1,0.3,0.5,0.8,1.0,1.3,1.6]:
        r=run(sg,0.8); r["sigma"]=sg; s1.append(r)
        print("  sigma %.1f | E1 %+8.1f | E2 %+7.1f | E3 %+6.1f | late A %.3f B %.3f"%(
          sg,r["d1"],r["d2"],r["d3"],r["qA"],r["qB"]))
    print("\n[sweep 2] length coupling beta, sigma fixed at real value %.2f"%sig_real)
    s2=[]
    for bt in [0.0,0.3,0.6,0.9,1.2,1.5]:
        r=run(sig_real,bt); r["beta"]=bt; s2.append(r)
        print("  beta %.1f | E1 %+8.1f | E2 %+7.1f | E3 %+6.1f | late A %.3f B %.3f"%(
          bt,r["d1"],r["d2"],r["d3"],r["qA"],r["qB"]))
    print("\n[check] nonzero TRUE advantage lamB=200 (B truly 100 s earlier), sigma real, beta 0.8")
    acc={k:[] for k in("d1","d2","d3")}
    for r_ in range(20):
        rng=np.random.default_rng(2000+r_)
        T,th,R=sim(4000,sig_real,0.8,300.,200.,0.4,0.2,0.45,rng=rng)
        a=estimators(R["A"],th); b=estimators(R["B"],th)
        acc["d1"].append(b[0]-a[0]);acc["d2"].append(b[1]-a[1]);acc["d3"].append(b[2]-a[2])
    print("  TRUE +100 s -> E1 %+.1f | E2 %+.1f | E3 %+.1f"%(
      np.mean(acc["d1"]),np.mean(acc["d2"]),np.mean(acc["d3"])))
    json.dump({"sigma_real":sig_real,"sweep_sigma":s1,"sweep_beta":s2},
              open(OUT/"montecarlo.json","w"),indent=2)
