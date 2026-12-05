"""Surrogate quality checks for Stack D plus a targeted independent test in Stack B."""
import csv
from pathlib import Path
import numpy as np
from scipy.stats import qmc,randint,sobol_indices
from sklearn.base import clone
from sklearn.metrics import mean_absolute_error,mean_squared_error,r2_score
from sklearn.model_selection import KFold,cross_val_predict
from stack_b.ml_methods import models
from stack_b.study import write_rows
from screen import ROOT

def read(path):
    with path.open() as f:return list(csv.DictReader(f))

def array(rows,cols):
    return np.array([[float(r[c]) for c in cols] for r in rows])

def score(target,model,split,y,pred):
    return dict(target=target,model=model,split=split,R2=r2_score(y,pred),
                RMSE=mean_squared_error(y,pred)**.5,MAE=mean_absolute_error(y,pred),
                max_abs_error=max(abs(y-pred)))

def run():
    rows=read(ROOT/"direct_D.csv")
    X=array(rows,["t_ifb","t_micro"])
    pool=models(2)
    # Reserve 30 geometries from the broad original sample before fitting;
    # all remaining rows, including extra thermal-pass designs, can be used in CV.
    broad=np.array([25,10])+(qmc.LatinHypercube(d=2,seed=417).random(150)*[91,41]).astype(int)
    candidates=sorted(set(map(tuple,broad)))
    rng=np.random.default_rng(72)
    held={candidates[i] for i in rng.choice(len(candidates),30,replace=False)}
    test=np.array([tuple(x) in held for x in X])
    assert test.sum()==30
    scores=[];indices=[];pred_rows=[];models_by_target={}
    targets=["q_hold","T_shell","T_micro_hot","SF_proxy"]
    for name in targets:
        y=array(rows,[name]).ravel()
        by_family={}
        for family,m in pool.items():
            p=cross_val_predict(clone(m),X[~test],y[~test],cv=KFold(5,shuffle=True,random_state=72))
            r=score(name,family,"development_5fold",y[~test],p);scores.append(r)
            by_family[family]=r["RMSE"]
        family=min(by_family,key=by_family.get)
        p=clone(pool[family]).fit(X[~test],y[~test]).predict(X[test])
        scores.append(score(name,family,"broad_holdout",y[test],p))
        for x,obs,pred in zip(X[test],y[test],p):
            pred_rows.append(dict(t_ifb=x[0],t_micro=x[1],target=name,reference=obs,predicted=pred))
        model=clone(pool[family]).fit(X,y);models_by_target[name]=model
        for n in (512,1024):
            s=sobol_indices(func=lambda a:model.predict(a.T)[None,:],n=n,
                            dists=[randint(25,116),randint(10,51)],random_state=7)
            for i,layer in enumerate(["ifb","micro"]):
                indices.append(dict(target=name,base_n=n,layer=layer,S1=s.first_order[i],ST=s.total_order[i]))
    write_rows(ROOT/"D_model_scores.csv",scores);write_rows(ROOT/"D_sobol.csv",indices)
    write_rows(ROOT/"D_holdout.csv",pred_rows)
    # Independent B qualification-region test uses the original DOE fits only.
    original=read(ROOT/"stack_b/python_fv_fe_results.csv")
    new=read(ROOT/"direct_B.csv")
    bnames=["t_ifb","t_board","t_micro"]
    train_x=array(original,bnames);test_x=array(new,bnames)
    assert not (set(map(tuple,train_x)) & set(map(tuple,test_x)))
    selected={r["target"]:r["family"] for r in read(ROOT/"stack_b/model_scores.csv") if r["split"]=="holdout"}
    pool_b=models(3)
    targeted=[]
    for name,family in selected.items():
        p=clone(pool_b[family]).fit(train_x,array(original,[name]).ravel()).predict(test_x)
        targeted.append(score(name,family,"new_thermal_region_B",array(new,[name]).ravel(),p))
    write_rows(ROOT/"B_targeted_scores.csv",targeted)

if __name__=="__main__":run()
