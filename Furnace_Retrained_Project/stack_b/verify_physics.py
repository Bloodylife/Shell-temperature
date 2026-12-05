"""Baseline verification, cooling history and mechanical parameter sensitivity."""
import numpy as np
from scipy.linalg import solve_banded
import study as m

def steady_fv(w, mat):
    t=np.linspace(1200.,85.,len(w));ts=85.
    for _ in range(100):
        half,g=m.conduction(t,w,mat,500.,1.)
        film=8+.8*m.SIGMA*((ts+273.15)**2+303.15**2)*(ts+576.30)
        gi,go=1/half[0],1/(half[-1]+1/film)
        ab=np.zeros((3,len(w)))
        ab[1]=np.r_[gi,g]+np.r_[g,go]; ab[0,1:]=ab[2,:-1]=-g
        rhs=np.zeros(len(w));rhs[0]=gi*1200;rhs[-1]=go*30
        new=solve_banded((1,1),ab,rhs)
        qout=(new[-1]-30)*go
        ts=30+qout/film
        if np.max(abs(new-t))<1.e-8:break
        t=new
    return (1200-new[0])*gi,qout,ts

def main():
    x=(70,30,30);widths=np.array([*x,1.5])/1000
    rows=[]
    for dx,dt,ny in [(.008,480,6),(.004,240,12),(.002,240,24),(.002,120,24),(.002,60,24),(.001,120,36)]:
        r=m.solve(x,dx,dt,ny)
        w,mat=m.mesh(widths,dx)
        qi,qo,ts=steady_fv(w,mat)
        rows.append(dict(dx_mm=dx*1000,max_dt_s=dt,ny=ny,ref_flux=r["q_hold"],FV_in=qi,FV_out=qo,
                         FV_shell_C=ts,energy_residual_frac=(qi-qo)/qi,**r))
    m.write_rows(m.HERE/"convergence.csv",rows)
    w,mat=m.mesh(widths,.002)
    times,t=m.temperatures(w,mat,120,500,8,.8,1.)
    time_rows=[]
    for tm,v in zip(times,t):
        half,g=m.conduction(v,w,mat,500,1.)
        shell=v[-1]
        for _ in range(5):
            shell=v[-1]-half[-1]*m.exterior_heat(shell,8,.8)
        b,mi=np.nonzero(np.diff(mat))[0][:2]
        time_rows.append(dict(time_s=tm,chamber_C=np.interp(tm,m.ENDS,m.HOT),shell_C=shell,
                              board_hot_C=v[b+1]+half[b+1]*g[b]*(v[b]-v[b+1]),
                              micro_hot_C=v[mi+1]+half[mi+1]*g[mi]*(v[mi]-v[mi+1])))
    m.write_rows(m.HERE/"baseline_history.csv",time_rows)
    checks=[]
    for ratio in (.5,1.,2.):
        original=m.E[0]
        try:
            m.E[0]=original*ratio
            r=m.solve(x,dx=.002,dt=120,ny=24)
            checks.append(dict(assumed_E_IFB_GPa=m.E[0]/1e9,required_strength_MPa=1.5*r["peak_IFB_MPa"],**r))
        finally:m.E[0]=original
    m.write_rows(m.HERE/"brick_modulus_sensitivity.csv",checks)
    # Homogeneous isotropic strip heated uniformly: plane strain creates out-of-plane
    # compression while two free in-plane principal stresses are zero.
    v=np.array([np.full(6,30.),np.full(6,130.)])
    val,*_=m.stresses(np.full(6,.005),np.zeros(6,dtype=int),np.array([0.,1.]),v,5,1.,False)
    assert val<1.,val
    print("Homogeneous coupon peak positive principal stress (Pa):",val)
    for r in rows:
        assert abs(r["energy_residual_frac"])<1e-7 and abs(r["FV_in"]/r["q_hold"]-1)<.005
    print("Energy and analytical cross-check passed.")
if __name__=="__main__":main()
