"""Independent analytical checks and export of the baseline thermal and elastic fields."""
import csv
import numpy as np
from screen import ROOT,solve_batch
from stack_b import study as fe

def run():
    summary=[]
    # Uniform cooling in a homogeneous, in-plane-free, out-of-plane restrained strip:
    # sigma_x = sigma_y = 0 and sigma_z = -E alpha DeltaT.
    temp=np.array([np.full(8,30.),np.full(8,20.)])
    p,*_=fe.stresses(np.full(8,.005),np.zeros(8,dtype=int),np.array([0.,1.]),temp,8,1.,False)
    target=fe.E[0]*fe.ALPHA[0]*10
    assert abs(p/target-1)<1e-8
    summary.append(dict(check="plane strain tensile stress, Pa",resolution="uniform coupon",reference=target,
                        computed=p,error_percent=100*abs(p/target-1)))
    # Fourier series solution for a homogeneous slab, initially 30 C. At t=0+ left
    # boundary jumps to 130 C and right remains 30 C (h=1e9 approximates Dirichlet).
    old=(fe.ENDS,fe.HOT)
    try:
        fe.ENDS,fe.HOT=[0.,120.],[130.,130.]
        for nx,dt in [(50,2.),(100,1.),(200,.5)]:
            w=np.full(nx,.1/nx)
            times,u=fe.temperatures(w,np.full(nx,3),dt,500.,1e9,0.,1.)
            x=(w.cumsum()-w/2)/.1;n=np.arange(1,151)[:,None]
            alpha=45/(7850*500)
            exact=30+100*(1-x-(2/np.pi*np.sin(n*np.pi*x)*np.exp(
                -(n*np.pi)**2*alpha*120/.1**2)/n).sum(axis=0))
            j=np.argmax(abs(exact-u[-1]))
            err=abs(exact[j]-u[-1,j])
            summary.append(dict(check="transient slab, C at max-error cell",resolution=f"{nx} cells, {dt} s",
                reference=exact[j],computed=u[-1,j],error_percent=100*err/100))
            assert err<.35
    finally:fe.ENDS,fe.HOT=old
    # Compare general four-stack screen against the earlier scalar through-wall solution.
    with (ROOT/"stack_b/python_fv_fe_results.csv").open() as f:rows=list(csv.DictReader(f))
    X=np.array([[float(r[n]) for n in fe.NAMES] for r in rows])
    q,ts,face=solve_batch(["JM26","board","micro"],X)
    for key,v in [("q_hold",q),("T_shell",ts),("T_board_hot",face["board"]),("T_micro_hot",face["micro"])]:
        ref=np.array([float(r[key]) for r in rows]);j=abs(ref-v).argmax()
        assert abs(ref[j]-v[j])<1e-5
        summary.append(dict(check="steady thermal "+key,resolution="150 existing B cases, worst absolute error",
            reference=ref[j],computed=v[j],error_percent=100*abs(ref[j]-v[j])/ref[j]))
    fe.write_rows(ROOT/"analytical_checks.csv",summary)
    widths=np.array([.07,.03,.03,.0015]);w,mat=fe.mesh(widths,.002)
    t,u=fe.temperatures(w,mat,120,500.,8.,.8,1.)
    critical,field=fe.stresses(w,mat,t,u,24,1.,False,return_field=True)
    edges=np.r_[0,w.cumsum()]*1000; xc=(edges[:-1]+edges[1:])/2
    rr=[]
    for iy,ix in np.ndindex(field.shape):
        rr.append(dict(critical_s=critical,x1_mm=edges[ix],x2_mm=edges[ix+1],
              y1_mm=100*iy/24,y2_mm=100*(iy+1)/24,principal1_MPa=field[iy,ix]))
    fe.write_rows(ROOT/"baseline_stress_field.csv",rr)
    labels=["JM26","board","micro","steel"];rr=[]
    for time in (14040,21240,critical,44640):
        i=np.argmin(abs(t-time))
        for xx,m,z in zip(xc,mat,u[i]):
            rr.append(dict(time_s=t[i],x_mm=xx,material=labels[m],temperature_C=z))
    fe.write_rows(ROOT/"baseline_profiles.csv",rr)
if __name__=="__main__":run()
