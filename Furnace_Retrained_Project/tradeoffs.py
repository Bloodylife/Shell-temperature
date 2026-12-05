"""Enumerate the thermal-only cost/flux tradeoff and re-solve its illustrative choices."""
import csv
import numpy as np
from structural import ROOT, load_grid,dimensions,solve_point,passes_thermal
from stack_b.study import write_rows

def run():
    selected=[];fronts=[]
    for stack,weights in [("B",[.96,1.32,3.60]),("D",[.96,3.60])]:
        options=[]
        for row in load_grid(stack):
            if int(row["thermal_pass"]):
                x=dimensions(stack,row); c=round(float(np.dot(x,weights)),8)
                options.append((c,float(row["q_W_m2"]),x))
        options.sort()
        best=np.inf;front=[]
        for c,q,x in options:
            if q<best:
                front.append((c,q,x));best=q
        for c,q,x in front:
            fronts.append(dict(stack=stack,layers_mm="/".join(map(str,x)),scenario_USD_m2=c,q_W_m2=q))
        F=np.array([[c,q] for c,q,_ in front])
        knee=np.linalg.norm((F-F.min(axis=0))/np.maximum(np.ptp(F,axis=0),1e-10),axis=1).argmin()
        for tag,idx in [("min_cost",0),("min_flux",-1),("balanced",knee)]:
            c,q,x=front[idx]
            r=solve_point(stack,x,.002,120.,24)
            selected.append(dict(stack=stack,role=tag,layers_mm="/".join(map(str,x)),scenario_USD_m2=c,
                q_W_m2=q,T_shell=r["T_shell"],board_hot_C=r.get("T_board_hot",""),
                micro_hot_C=r["T_micro_hot"],ratio=r["SF_proxy"],thermal_pass=passes_thermal(r),
                full_pass=passes_thermal(r) and r["SF_proxy"]>=1.5))
    write_rows(ROOT/"thermal_only_front.csv",fronts)
    write_rows(ROOT/"tradeoff_fine_checks.csv",selected)

if __name__=="__main__":run()
