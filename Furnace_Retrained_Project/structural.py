"""Direct transient and stress runs for qualified Stack D geometries and new B points."""
import argparse
import csv
import gzip
import os
from pathlib import Path
import numpy as np
from scipy.stats import qmc
from screen import ROOT, STACKS, solve_batch
from stack_b import study as fe

def load_grid(stack):
    with gzip.open(ROOT/f"thermal_{stack}.csv.gz","rt") as f:
        return list(csv.DictReader(f))

def dimensions(stack,row):
    return tuple(int(row[m+"_mm"]) for m in STACKS[stack][0])

def design_points(stack):
    rows=load_grid(stack)
    good={dimensions(stack,r) for r in rows if int(r["thermal_pass"])}
    rng=np.random.default_rng(4483)
    if stack=="B":
        with (ROOT/"stack_b"/"python_fv_fe_results.csv").open() as f:
            prior={tuple(int(float(r[n])) for n in fe.NAMES) for r in csv.DictReader(f)}
        candidates=sorted(good-prior)
        return [candidates[i] for i in sorted(rng.choice(len(candidates),150,replace=False))]
    bounds=STACKS[stack][1]
    sample=qmc.LatinHypercube(d=2,seed=417).random(150)
    n=np.array([hi-lo+1 for lo,hi in bounds])
    draw=set(map(tuple,np.array([lo for lo,_ in bounds])+(sample*n).astype(int)))
    return sorted(good|draw)

def solve_point(stack,x,dx=.004,dt=240.,ny=12,**opts):
    if stack=="B":return fe.solve(x,dx,dt,ny,**opts)
    widths=np.asarray([*x,1.5])/1000
    w,local_mat=fe.mesh(widths,dx)
    # Reuse the JM26, MICROTHERM and steel material entries of the four-layer solver.
    mat=np.asarray([0,2,3])[local_mat]
    hc=opts.get("hc",500.);h=opts.get("h",8.);eps=opts.get("eps",.8)
    scale=opts.get("kscale",1.)
    times,temp=fe.temperatures(w,mat,dt,hc,h,eps,scale)
    stress,t,xx,yy=fe.stresses(w,mat,times,temp,ny,opts.get("emult",1.),False)
    # Integrate k(T) for the specified boundary and scaled contact/conductivity scenario.
    from screen import propagate
    from scipy.optimize import brentq
    def balance(ts):
        q=fe.exterior_heat(ts,h,eps);d=ts;face={}
        for j in (2,1,0):
            key=["JM26","micro","steel"][j]
            d=propagate(d,q*widths[j]/scale,key)
            face[key]=d
            if j:d+=q/hc
        return q,face
    ts=brentq(lambda a:balance(a)[1]["JM26"]-1200,30,1200)
    q,face=balance(ts)
    return dict(t_ifb=x[0],t_micro=x[1],q_hold=q,T_shell=ts,T_micro_hot=face["micro"],
                peak_IFB_MPa=stress/1e6,SF_proxy=fe.COLD_MOR_PA/stress if stress>=1 else None,
                critical_s=t,critical_x_mm=1000*xx,critical_y_mm=1000*yy,
                cost_scenario_USD_m2=(.96*x[0]+3.60*x[1]))

def passes_thermal(r):
    return r["T_shell"]<=80 and r.get("T_board_hot",0)<=1000 and r["T_micro_hot"]<=1000

def run(stack):
    cases=design_points(stack)
    results=[]
    for i,x in enumerate(cases,1):
        r=solve_point(stack,x)
        r["thermal_pass"]=passes_thermal(r)
        r["all_pass"]=r["thermal_pass"] and r["SF_proxy"] is not None and r["SF_proxy"]>=1.5
        results.append(r)
        if i%50==0:print(stack,i,"/",len(cases),flush=True)
    fe.write_rows(ROOT/f"direct_{stack}.csv",results)
    qualified=[r for r in results if r["thermal_pass"]]
    best=max(qualified,key=lambda r:r["SF_proxy"])
    names=fe.NAMES if stack=="B" else ["t_ifb","t_micro"]
    x=tuple(best[n] for n in names)
    scenarios={"nominal":{},"low_contact":{"hc":200},"high_contact":{"hc":2000},
               "low_film":{"h":6},"high_film":{"h":12},"low_k":{"kscale":.85},
               "high_k":{"kscale":1.15},"lower_emissivity":{"eps":.6},
               "soft_insulation":{"emult":.2},"stiff_insulation":{"emult":5}}
    fine=[]
    for tag,params in scenarios.items():
        r=solve_point(stack,x,.002,120.,24,**params)
        fine.append(dict(scenario=tag,**r))
    for dx,dt,ny in [(.004,240.,12),(.002,60.,24),(.001,120.,36)]:
        fine.append(dict(scenario=f"refinement_{dx}_{dt}_{ny}",**solve_point(stack,x,dx,dt,ny)))
    fe.write_rows(ROOT/f"refined_{stack}.csv",fine)
    print(stack, len(qualified), "qualified thermal; highest nominal SF",best["SF_proxy"],"at",x,flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stack",choices=["B","D"])
    run(parser.parse_args().stack)
