"""Conditional FE sensitivity at the lowest-heat-loss qualified B and D walls."""
from contextlib import ExitStack
from unittest.mock import patch
import numpy as np
import pandas as pd
from retrain import OUT, load_materials, CURVES
from stack_b import study as fe


def run():
    load_materials()
    props = pd.read_csv(OUT/"reference_data.csv")
    grid = pd.read_csv(OUT/"direct_grade_screen.csv")
    rows = []
    for stack, ids in [("B",[0,1,2,3]),("D",[0,2,3])]:
        best = grid.loc[grid["stack"]==stack].sort_values("pass_min_flux").iloc[0]
        grades = best.grades.split("/")
        assert grades[0]=="JM23" and grades[-1]=="micro"
        mm = list(map(int,best.pass_min_flux_mm.split("/")))
        def property_value(name):
            return props.loc[(props.grade=="JM23")&(props.property==name),"value"].item()
        for name, modulus, cp, alpha, dx, dt, ny in [
            ("central",3.,1000.,5e-6,.002,120,24),("refined",3.,1000.,5e-6,.001,60,36),
            ("E 1 GPa",1.,1000.,5e-6,.002,120,24),("E 6 GPa",6.,1000.,5e-6,.002,120,24),
            ("cp 800",3.,800.,5e-6,.002,120,24),("cp 1200",3.,1200.,5e-6,.002,120,24),
            ("alpha 4e-6",3.,1000.,4e-6,.002,120,24),("alpha 6e-6",3.,1000.,6e-6,.002,120,24)]:
            t,k = CURVES["JM23"]
            overrides = {"TK":[t,*fe.TK[1:]], "KV":[k,*fe.KV[1:]],
                         "E":np.array([modulus*1e9,*fe.E[1:]]),
                         "CP":[([30,1200],[cp,cp]),*fe.CP[1:]],
                         "ALPHA":[alpha,*fe.ALPHA[1:]],"RHO":[property_value("density"),*fe.RHO[1:]]}
            with ExitStack() as overrides_scope:
                for attr,value in overrides.items():
                    overrides_scope.enter_context(patch.object(fe,attr,value))
                w,mat=fe.mesh(np.r_[mm,1.5]/1000,dx)
                mat=np.asarray(ids)[mat]
                times,temp=fe.temperatures(w,mat,dt,500.,8.,.8,1.)
                peak,at,xx,yy=fe.stresses(w,mat,times,temp,ny,1.,False)
            stress=peak/1e6
            rows.append([stack,best.grades,best.pass_min_flux_mm,name,modulus,cp,alpha,dx,dt,ny,
                         stress,property_value("cold_flexural_MOR")/stress,1.5*stress,at,xx*1000,yy*1000])
    cols = ["stack","grades","mm","scenario","brick_E_GPa","brick_cp_J_kgK","alpha_1_K","dx_m","dt_s",
            "ny","peak_tension_MPa","cold_strength_ratio","required_allowable_MPa","critical_s","x_mm","y_mm"]
    pd.DataFrame(rows,columns=cols).to_csv(OUT/"lead_FE_scenarios.csv",index=False)


if __name__=="__main__":
    run()

