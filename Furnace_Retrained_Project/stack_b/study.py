"""Independent flat-wall model. Run from the package directory with python study.py.
NumPy and SciPy required. Temperatures in deg C, dimensions in SI except input mm.
Produces grade-specific screening estimates under the explicit assumptions in README.md.
"""
from pathlib import Path
import csv
import math
import sys
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
NAMES = ["t_ifb", "t_board", "t_micro"]
TK = [[400,600,800,1000,1100],[200,400,600,800,1000],[200,400,600,800],[30,1200]]
KV = [[.25,.27,.30,.33,.33],[.05,.08,.11,.15,.19],[.023,.026,.031,.039],[45.,45.]]
RHO = [800.,330.,240.,7850.]
# Provisional cp for brick, board and steel. Source-backed table for microporous.
CP = [([30,1200],[1000,1000]),([30,1200],[1000,1000]),
      ([200,400,600,800],[920,1000,1040,1080]),([30,1200],[500,500])]
E = np.array([3e9,0.1e9,0.08e9,200e9])
NU = [.20,.20,.20,.30]
ALPHA = [5e-6,5e-6,5e-6,12e-6]
COLD_MOR_PA = 1.5e6
AMBIENT = 30.
SIGMA = 5.670374419e-8
ENDS = [0,14040,21240,44640,62640]
HOT = [30,1200,1200,30,30]


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def mesh(widths, dx):
    counts = np.maximum(2, np.ceil(widths/dx).astype(int))
    # Resolve brick surface stresses at heating and cooling transitions.
    cells = [np.full(n, width/n) for width,n in zip(widths,counts)]
    brick = cells[0]
    cells[0] = np.r_[np.full(8,brick[0]/8),brick[1:-1],np.full(8,brick[-1]/8)]
    w = np.concatenate(cells)
    mat = np.repeat(np.arange(len(widths)),[len(c) for c in cells])
    return w, mat


def prop(t, mat, tables):
    result = np.empty_like(t)
    for i,(xs,ys) in enumerate(tables):
        mask = mat == i
        result[mask] = np.interp(t[mask],xs,ys)
    return result


def conduction(t, w, mat, hc, kscale):
    k = kscale*prop(t,mat,zip(TK,KV))
    half = w/(2*k)
    edges = 1/(half[:-1]+half[1:]+(mat[:-1]!=mat[1:])/hc)
    return half, edges


def exterior_heat(ts, h, eps):
    return h*(ts-AMBIENT)+eps*SIGMA*((ts+273.15)**4-(AMBIENT+273.15)**4)


def exact_steady(widths, hc, h, eps, kscale):
    # Integrate each piecewise-linear k(T), clamped at both table ends.
    curves = []
    for xs,ys in zip(TK,KV):
        grid = np.unique([0,*xs,5000])
        k = np.interp(grid,xs,ys)*kscale
        slope = np.diff(k)/np.diff(grid)
        cum = np.r_[0,np.cumsum(np.diff(grid)*(k[1:]+k[:-1])/2)]
        curves.append((grid,k,slope,cum))

    def walk(ts):
        q = exterior_heat(ts,h,eps)
        tt = ts
        hotface = {}
        for j in (3,2,1,0):
            x,k,s,cum = curves[j]
            a = min(np.searchsorted(x,tt,side="right")-1,len(s)-1)
            d = tt-x[a]
            target = cum[a]+k[a]*d+.5*s[a]*d*d+q*widths[j]
            b = min(np.searchsorted(cum,target,side="right")-1,len(s)-1)
            delta = target-cum[b]
            tt = x[b]+2*delta/(k[b]+np.sqrt(k[b]**2+2*s[b]*delta))
            hotface[j] = tt
            if j: tt += q/hc
        return tt,q,hotface
    ts = brentq(lambda x:walk(x)[0]-1200,30.,1500.,xtol=1e-10)
    _,q,face = walk(ts)
    return q, ts, face[1],face[2]


def temperatures(w, mat, dt, hc, h, eps, kscale):
    times = [0.]
    for a,b in zip(ENDS,ENDS[1:]):
        times.extend(np.linspace(a,b,math.ceil((b-a)/dt)+1)[1:])
    times = np.asarray(times)
    hist = [np.full(len(w),30.)]
    rho = np.asarray(RHO)[mat]
    for it, time in enumerate(times[1:]):
        old = hist[-1]
        t = old.copy()
        hot = np.interp(time,ENDS,HOT)
        ts = t[-1]
        for _ in range(18):
            half,g = conduction(t,w,mat,hc,kscale)
            cap = rho*w*prop((t+old)/2,mat,CP)/(time-times[it])
            film = h + eps*SIGMA*((ts+273.15)**2+(AMBIENT+273.15)**2)*(ts+AMBIENT+546.30)
            inside, outside = 1/half[0],1/(half[-1]+1/film)
            band = np.zeros((3,len(w)))
            band[0,1:] = band[2,:-1] = -g
            band[1] = cap + np.r_[inside,g]+np.r_[g,outside]
            rhs = old*cap
            rhs[0] += hot*inside
            rhs[-1] += AMBIENT*outside
            new = solve_banded((1,1),band,rhs,check_finite=False)
            new_ts = AMBIENT + outside*(new[-1]-AMBIENT)/film
            err = max(np.max(np.abs(new-t)), abs(new_ts-ts))
            t,ts = new,new_ts
            if err < 1e-6: break
        else: raise RuntimeError("Nonlinear transient iteration failed.")
        hist.append(t)
    return times,np.array(hist)


def stresses(w, mat, times, temp, ny, emult, top_fixed, return_field=False, plane_stress=False):
    # Bilinear rectangular displacement elements; 2x2 Gauss integration.
    nx = len(w)
    dy = .100/ny
    ndof = 2*(nx+1)*(ny+1)
    ri,ci,kv,fr,fc,fv = [],[],[],[],[],[]
    cells = []
    def strain_matrix(a,b,dx):
        gx = np.array([-(1-b),1-b,1+b,-(1+b)])/(2*dx)
        gy = np.array([-(1-a),-(1+a),1+a,1-a])/(2*dy)
        B = np.zeros((3,8))
        B[0,0::2],B[1,1::2]=gx,gy
        B[2,0::2],B[2,1::2]=gy,gx
        return B
    for col,dx in enumerate(w):
        m = mat[col]
        young = E[m]*(emult if m in (1,2) else 1)
        nu = NU[m]
        mu = young/(2*(1+nu))
        lam = young*nu/((1+nu)*(1-2*nu))
        if plane_stress:
            lam = young*nu/(1-nu**2)
        D = np.array([[lam+2*mu,lam,0],[lam,lam+2*mu,0],[0,0,mu]])
        beta = (3*lam+2*mu)*ALPHA[m]
        if plane_stress:
            beta = young*ALPHA[m]/(1-nu)
        ke,fe = np.zeros((8,8)),np.zeros(8)
        for a in (-1/np.sqrt(3),1/np.sqrt(3)):
            for b in (-1/np.sqrt(3),1/np.sqrt(3)):
                B = strain_matrix(a,b,dx)
                ke += B.T@D@B*dx*dy/4
                fe += (B[0]+B[1])*beta*dx*dy/4
        for row in range(ny):
            n = row*(nx+1)+col
            nodes = np.array([n,n+1,n+nx+2,n+nx+1])
            ds = np.stack((2*nodes,2*nodes+1),axis=1).ravel()
            ri.extend(np.repeat(ds,8)); ci.extend(np.tile(ds,8)); kv.extend(ke.ravel())
            fr.extend(ds); fc.extend([col]*8); fv.extend(fe)
            if m==0:
                cells.append((ds,col,row,strain_matrix(0,0,dx)))
    K = coo_matrix((kv,(ri,ci)),shape=(ndof,ndof)).tocsc()
    loads = coo_matrix((fv,(fr,fc)),shape=(ndof,nx)).toarray()
    free = np.ones(ndof,dtype=bool)
    free[0] = False
    free[np.arange(nx+1)*2+1] = False
    if top_fixed: free[2*(ny*(nx+1)+np.arange(nx+1))+1] = False
    influence = np.zeros((ndof,nx))
    influence[free] = splu(K[free][:,free]).solve(loads[free])
    U = influence@(temp-30).T
    mu = E[0]/(2*(1+NU[0]))
    lam = E[0]*NU[0]/((1+NU[0])*(1-2*NU[0]))
    if plane_stress:
        lam = E[0]*NU[0]/(1-NU[0]**2)
    beta0 = E[0]*ALPHA[0]/(1-NU[0]) if plane_stress else (3*lam+2*mu)*ALPHA[0]
    peak = (0.,0,0,0)
    field = [] if return_field else None
    for ds,col,row,B in cells:
        ex,ey,gamma = B@U[ds]
        common = lam*(ex+ey)-beta0*(temp[:,col]-30)
        sx,sy = common+2*mu*ex,common+2*mu*ey
        principal = np.maximum(0. if plane_stress else common,(sx+sy)/2+np.hypot((sx-sy)/2,mu*gamma))
        if return_field:
            field.append((col,row,principal))
        i = principal.argmax()
        if principal[i]>peak[0]: peak=(principal[i],times[i],col,row)
    value,t,col,row = peak
    if return_field:
        i = int(np.argmin(abs(times-t)))
        contour = np.empty((ny,int(np.sum(mat==0))))
        for ix,iy,history in field:
            contour[iy,ix] = history[i]/1.e6
        return t,contour
    return value,t,w[:col].sum()+w[col]/2,(row+.5)*dy


def solve(x, dx=.004, dt=240., ny=12, hc=500., h=8., eps=.8, kscale=1., emult=1., top_fixed=False):
    widths = np.asarray([*x,1.5])/1000
    q,ts,tb,tm = exact_steady(widths,hc,h,eps,kscale)
    w,mat = mesh(widths,dx)
    times,temp = temperatures(w,mat,dt,hc,h,eps,kscale)
    stress,t,xx,yy = stresses(w,mat,times,temp,ny,emult,top_fixed)
    r = dict(zip(NAMES,x))
    r.update(q_hold=q,T_shell=ts,T_board_hot=tb,T_micro_hot=tm,
             peak_IFB_MPa=stress/1e6,SF_proxy=COLD_MOR_PA/stress if stress>=1. else None,critical_s=t,
             critical_x_mm=xx*1000,critical_y_mm=yy*1000,
             cost_scenario_USD_m2=np.dot(widths[:3],np.array(RHO[:3])*[1.2,4,15]))
    return r


if __name__ == "__main__":
    if len(sys.argv)>1 and sys.argv[1]=="baseline":
        for dx,dt,ny in [(.008,480,6),(.004,240,12),(.002,120,24),(.002,60,24)]:
            print(dx,dt,ny,solve([70,30,30],dx,dt,ny),flush=True)
    else:
        with (HERE/"doe_points.csv").open() as f:
            designs=[tuple(int(float(r[n])) for n in NAMES) for r in csv.DictReader(f)]
        rows=[]
        for x in designs:
            rows.append(solve(x))
            if len(rows)%25==0: print(len(rows),"of",len(designs),flush=True)
        write_rows(HERE/"python_fv_fe_results.csv",rows)
