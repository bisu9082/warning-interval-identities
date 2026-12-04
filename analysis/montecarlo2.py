#!/usr/bin/env python3
"""Monte Carlo v2. Explicit length-biased failure.
T ~ lognormal(median M, sigma);  t_haz = rho*T, rho~U(.2,.8)
Detector X:
  late-call prob  q_X(T) = clip(q0_X * (T/M)**gamma, 0, 1)      <- length bias, exponent gamma
    late  -> t_call = t_haz + U*(T - t_haz)
  else early with prob p_X -> lead ~ Exp(lam_X) truncated to [0, 0.95*t_haz]
  else no call
TRUE conditional advantage = lam_B - lam_A  (known by construction).
Question: which estimator reports it, and how does the answer move with sigma and gamma?
"""
import numpy as np, json
from pathlib import Path
OUT=Path("leakage")

def one(n,sigma,gamma,q0A,q0B,pA,pB,lamA,lamB,M=2000.0,rng=None):
    rng=rng or np.random.default_rng(0)
    T=M*np.exp(rng.normal(0,sigma,n)); th=T*rng.uniform(0.2,0.8,n)
    out={}
    for tag,q0,p,lam in (("A",q0A,pA,lamA),("B",q0B,pB,lamB)):
        q=np.clip(q0*(T/M)**gamma,0,1)
        u=rng.random(n); late=u<q
        early=(~late)&(rng.random(n)<p)
        tc=np.full(n,np.nan)
        tc[late]=th[late]+rng.random(late.sum())*(T[late]-th[late])
        lead=np.minimum(rng.exponential(lam,n),0.95*th)
        tc[early]=th[early]-lead[early]
        out[tag]=tc
    return T,th,out

def est(tc,th,T):
    raw=np.where(np.isfinite(tc),th-tc,0.0)
    w=np.isfinite(tc)&(tc<th); l=np.isfinite(tc)&(tc>=th)
    return dict(E1=raw.mean(),E2=np.maximum(raw,0).mean(),
                E3=(th[w]-tc[w]).mean() if w.any() else np.nan,
                E4=np.median(th[w]-tc[w]) if w.any() else np.nan,
                qlate=l.mean(),ov=(tc[l]-th[l]).mean() if l.any() else 0.0,
                ETlate=T[l].mean() if l.any() else 0.0)

def run(sigma,gamma,lamA=300.,lamB=300.,q0A=.12,q0B=.07,pA=.55,pB=.50,n=20000,reps=12):
    A={};B={}
    for r in range(reps):
        rng=np.random.default_rng(500+r)
        T,th,R=one(n,sigma,gamma,q0A,q0B,pA,pB,lamA,lamB,rng=rng)
        a=est(R["A"],th,T); b=est(R["B"],th,T)
        for k in a: A.setdefault(k,[]).append(a[k]); B.setdefault(k,[]).append(b[k])
    A={k:float(np.mean(v)) for k,v in A.items()}; B={k:float(np.mean(v)) for k,v in B.items()}
    return {"d_E1":B["E1"]-A["E1"],"d_E2":B["E2"]-A["E2"],"d_E3":B["E3"]-A["E3"],
            "d_E4":B["E4"]-A["E4"],"qA":A["qlate"],"qB":B["qlate"],
            "ovA":A["ov"],"ovB":B["ov"],
            "bias_formula":A["qlate"]*A["ov"]-B["qlate"]*B["ov"]}

if __name__=="__main__":
    dur=np.load("Step4/dur.npy"); SR=float(np.std(np.log(dur),ddof=1))
    print("real sigma(log T) = %.2f | TRUE conditional advantage = 0 s (lamA=lamB=300)\n"%SR)
    res={"sigma_real":SR,"sweeps":{}}
    for gamma in [0.0,1.0,2.0]:
        print("gamma = %.1f  (0 = failures independent of duration)"%gamma)
        rows=[]
        for sg in [0.2,0.4,0.6,0.78,1.0,1.2,1.5]:
            r=run(sg,gamma); r["sigma"]=sg; rows.append(r)
            print("   sigma %.2f | E1 %+9.1f | E2 %+8.1f | E3 %+6.1f | E4 %+6.1f |"
                  " qA %.3f qB %.3f | ov A %6.0f B %6.0f | formula %+8.1f"%(
                sg,r["d_E1"],r["d_E2"],r["d_E3"],r["d_E4"],r["qA"],r["qB"],
                r["ovA"],r["ovB"],r["bias_formula"]))
        res["sweeps"][f"gamma{gamma}"]=rows
        print()
    print("[validation] TRUE advantage +150 s (lamB=450), sigma real, gamma 1.0")
    v=run(SR,1.0,lamA=300.,lamB=450.)
    print("   E1 %+.1f | E2 %+.1f | E3 %+.1f | E4 %+.1f   (truth +150)"%(
      v["d_E1"],v["d_E2"],v["d_E3"],v["d_E4"]))
    res["validation_true150"]=v
    json.dump(res,open(OUT/"montecarlo2.json","w"),indent=2)
