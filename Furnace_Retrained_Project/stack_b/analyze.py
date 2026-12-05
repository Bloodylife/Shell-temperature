"""Fit five independent FV/FE responses and search the declared whole-mm domain."""
import csv
import itertools
import math
from pathlib import Path
import numpy as np
from sklearn.base import clone
from sklearn.model_selection import KFold, cross_val_predict, train_test_split
from sklearn.metrics import r2_score, mean_absolute_error, mean_squared_error
from scipy.stats import sobol_indices, randint
from study import HERE, NAMES, RHO, write_rows, solve
from ml_methods import models, nsga_candidates

TARGETS=["q_hold","T_shell","SF_proxy","T_board_hot","T_micro_hot"]
BOUNDS=[(25,115),(10,50),(10,50)]
PRICE=np.array([1.2,4.,15.])*RHO[:3]/1000
def feasible(row):
    return (row["T_shell"]<=80 and row["T_board_hot"]<=1000 and row["T_micro_hot"]<=1000
            and row["SF_proxy"] is not None and row["SF_proxy"]>=1.5)

def analyze():
    with (HERE/"python_fv_fe_results.csv").open() as f:
        data=[{n:float(v) for n,v in r.items()} for r in csv.DictReader(f)]
    X=np.array([[r[n] for n in NAMES] for r in data])
    dev,test=train_test_split(np.arange(len(X)),random_state=1,test_size=.2)
    fitted={}; scores=[]; parity=[]; indices=[]
    pool=models()
    for target in TARGETS:
        y=np.array([r[target] for r in data])
        ranking={}
        for family,m in pool.items():
            p=cross_val_predict(clone(m),X[dev],y[dev],cv=KFold(5,shuffle=True,random_state=1))
            err=math.sqrt(mean_squared_error(y[dev],p))
            ranking[family]=err
            scores.append(dict(target=target,family=family,split="development_cv",R2=r2_score(y[dev],p),RMSE=err,MAE=mean_absolute_error(y[dev],p)))
        name=min(ranking,key=ranking.get)
        p=clone(pool[name]).fit(X[dev],y[dev]).predict(X[test])
        for i,yp in zip(test,p):
            parity.append(dict(zip(NAMES,X[i]),target=target,reference=y[i],predicted=yp))
        scores.append(dict(target=target,family=name,split="holdout",R2=r2_score(y[test],p),
                           RMSE=mean_squared_error(y[test],p)**.5,MAE=mean_absolute_error(y[test],p)))
        fitted[target]=clone(pool[name]).fit(X,y)
        print(scores[-1],flush=True)
        for n in [512,1024]:
            idx=sobol_indices(func=lambda a:fitted[target].predict(a.T)[None,:],n=n,
                              dists=[randint(25,99),randint(10,51),randint(10,51)],random_state=1)
            for j,layer in enumerate(NAMES):
                indices.append(dict(target=target,layer=layer,base_n=n,S1=idx.first_order[j],ST=idx.total_order[j]))
    write_rows(HERE/"model_scores.csv",scores)
    write_rows(HERE/"holdout_predictions.csv",parity)
    write_rows(HERE/"sobol_indices.csv",indices)
    def evaluate(x,fitted):
        y={t:fitted[t].predict(x) for t in TARGETS}
        G=np.column_stack([1.5-y["SF_proxy"],y["T_shell"]-80,
                           np.maximum(y["T_board_hot"],y["T_micro_hot"])-1000,x.sum(axis=1)+1.5-200])
        return y,x@PRICE,None,G
    population=nsga_candidates(fitted,evaluate)
    _,_,_,g=evaluate(population,fitted)
    total=0; ts_pass=0; n_feasible=0; max_sf=-np.inf; best_thermal=None; front=[]
    points=(x for x in itertools.product(*(range(a,b+1) for a,b in BOUNDS)) if sum(x)<=198.5)
    while batch:=list(itertools.islice(points,512)):
        a=np.asarray(batch)
        y,c,_,g2=evaluate(a,fitted)
        total+=len(a)
        th=(g2[:,1:]<=0).all(axis=1)
        ts_pass+=int(th.sum())
        ok=th&(g2[:,0]<=0)
        n_feasible+=int(ok.sum())
        max_sf=max(max_sf,max(y["SF_proxy"]))
        for i in np.flatnonzero(ok):
            front.append(dict(zip(NAMES,a[i]),q_hold=y["q_hold"][i],cost=c[i]))
        if th.any():
            i=np.argmax(np.where(th,y["SF_proxy"],-np.inf))
            if best_thermal is None or y["SF_proxy"][i]>best_thermal["SF_proxy"]:
                best_thermal=dict(zip(NAMES,a[i]),**{k:v[i] for k,v in y.items()})
    if front:
        front.sort(key=lambda r:(r["cost"],r["q_hold"]))
        kept=[]; lowest=np.inf
        for r in front:
            if r["q_hold"]<lowest:
                kept.append(r); lowest=r["q_hold"]
        write_rows(HERE/"surrogate_front.csv",kept)
    diagnostic=[r for r in data if r["T_shell"]<=80 and max(r["T_board_hot"],r["T_micro_hot"])<=1000]
    picks=[("max_strength_ratio_in_DOE",max(data,key=lambda r:r["SF_proxy"]))]
    if diagnostic:
        picks.extend([("max_strength_ratio_thermal_DOE",max(diagnostic,key=lambda r:r["SF_proxy"])),
                      ("lowest_flux_thermal_DOE",min(diagnostic,key=lambda r:r["q_hold"]))])
    if best_thermal:picks.append(("max_strength_ratio_thermal_surrogate",best_thermal))
    checks=[]
    for label,r in picks:
        x=tuple(int(r[n]) for n in NAMES)
        result=solve(x,dx=.002,dt=120,ny=24)
        pred={k+"_predicted":fitted[k].predict(np.array(x)[None,:])[0] for k in TARGETS}
        checks.append(dict(role=label,**result,**pred,passes_all=feasible(result)))
    write_rows(HERE/"direct_refinement_checks.csv",checks)
    write_rows(HERE/"search_summary.csv",[dict(DOE_points=len(data),DOE_thermal=len(diagnostic),
               DOE_all=sum(feasible(r) for r in data),grid_evaluated=total,grid_pred_thermal=ts_pass,
               grid_pred_all=n_feasible,grid_max_pred_SF=max_sf,NSGA2_final_population=len(population),
               NSGA2_pred_all=int((g<=0).all(axis=1).sum()))])
    x=tuple(int(best_thermal[n]) for n in NAMES) if best_thermal else (70,30,30)
    scenarios={"reference":{},"k_low":{"kscale":.85},"k_high":{"kscale":1.15},
               "contact_low":{"hc":200},"contact_high":{"hc":2000},
               "emissivity_low":{"eps":.6},"emissivity_high":{"eps":.9},
               "convection_low":{"h":6},"convection_high":{"h":12},
               "stiffer_boards":{"emult":5},"softer_boards":{"emult":.2},
               "top_normal_fixed":{"top_fixed":True},
               "combined":{"kscale":1.15,"eps":.6,"h":6,"emult":5}}
    cases=[]
    for label,opts in scenarios.items():
        r=solve(x,dx=.002,dt=120,ny=24,**opts)
        cases.append(dict(scenario=label,**r,passes_all=feasible(r)))
    write_rows(HERE/"robustness.csv",cases)

if __name__=="__main__":analyze()
