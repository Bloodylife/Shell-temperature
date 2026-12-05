"""Sensitivity to the mechanical representation. Temperature histories stay fixed per geometry."""
import numpy as np
from screen import ROOT
from stack_b import study as fe

def run():
    rows=[]
    for label,x,indices in [("B baseline",[70,30,30],[0,1,2,3]),("B thermal candidate",[92,49,28],[0,1,2,3]),
                            ("D thermal candidate",[91,39],[0,2,3])]:
        w,local=fe.mesh(np.array(x+[1.5])/1000,.002);mat=np.array(indices)[local]
        times,T=fe.temperatures(w,mat,120,500.,8.,.8,1.)
        for mode,plane,isolated in [("bonded plane strain",False,False),("bonded plane stress",True,False),
                                    ("isolated hot brick plane strain",False,True),("isolated hot brick plane stress",True,True)]:
            keep=mat==0 if isolated else np.ones(len(mat),dtype=bool)
            val,t,xx,yy=fe.stresses(w[keep],mat[keep],times,T[:,keep],24,1.,False,plane_stress=plane)
            rows.append(dict(case=label,geometry_mm="/".join(map(str,x)),mechanical_model=mode,
                             peak_MPa=val/1e6,strength_ratio=fe.COLD_MOR_PA/val if val>1 else "",
                             critical_s=t,x_mm=xx*1000,y_mm=yy*1000))
    uniform=np.array([np.full(6,30.),np.full(6,20.)])
    val,*_=fe.stresses(np.full(6,.005),np.zeros(6,int),np.array([0.,1.]),uniform,6,1.,False,plane_stress=True)
    assert abs(val)<1e-5,"Free in-plane coupon must remain stress-free in plane stress."
    fe.write_rows(ROOT/"mechanical_alternatives.csv",rows)
if __name__=="__main__":run()
