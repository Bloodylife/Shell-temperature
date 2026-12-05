"""Compare surrogate temperature pass/fail against the direct grid; includes training locations."""
import csv
import gzip
import numpy as np
from sklearn.base import clone
from screen import ROOT
from stack_b.ml_methods import models
from check_models import read,array
from stack_b.study import write_rows

def compare():
    summary=[]
    for stack,features,targets in [
        ("B",["t_ifb","t_board","t_micro"],["T_shell","T_board_hot","T_micro_hot"]),
        ("D",["t_ifb","t_micro"],["T_shell","T_micro_hot"])]:
        if stack=="B":
            training=read(ROOT/"stack_b/python_fv_fe_results.csv")
            family={r["target"]:r["family"] for r in read(ROOT/"stack_b/model_scores.csv") if r["split"]=="holdout"}
            dims=["JM26_mm","board_mm","micro_mm"]
        else:
            training=read(ROOT/"direct_D.csv")
            family={r["target"]:r["model"] for r in read(ROOT/"D_model_scores.csv") if r["split"]=="broad_holdout"}
            dims=["JM26_mm","micro_mm"]
        methods=models(len(features));X=array(training,features)
        fitted=[clone(methods[family[t]]).fit(X,array(training,[t]).ravel()) for t in targets]
        tp=tn=fp=fn=0
        with gzip.open(ROOT/f"thermal_{stack}.csv.gz","rt") as f:
            import itertools
            reader=csv.DictReader(f)
            while batch:=list(itertools.islice(reader,512)):
                x=array(batch,dims)
                truth=np.asarray([r["thermal_pass"]=="1" for r in batch])
                pred=np.ones(len(x),dtype=bool)
                for t,model in zip(targets,fitted):
                    pred &= model.predict(x)<=(80 if t=="T_shell" else 1000)
                tp+=int(np.sum(pred&truth));tn+=int(np.sum(~pred&~truth))
                fp+=int(np.sum(pred&~truth));fn+=int(np.sum(~pred&truth))
        summary.append(dict(stack=stack,true_pass=tp,false_pass=fp,missed_pass=fn,true_reject=tn,
                            surrogate_pass=tp+fp,direct_pass=tp+fn))
    write_rows(ROOT/"temperature_classification.csv",summary)
if __name__=="__main__":compare()
