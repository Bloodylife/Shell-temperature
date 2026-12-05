"""Direct steady heat-balance search on all four material stacks, one square metre.
Run in Python 3.12 with NumPy. All layer thicknesses entered in millimetres.
"""
import csv
import gzip
import itertools
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
# Conductivity at mean test temperatures, W/(m K); clamp outside source range.
CURVES = {
    "SK36": ([400,600,800,1000],[1.6,1.6,1.6,1.7]),
    "JM26": ([400,600,800,1000,1100],[.25,.27,.30,.33,.33]),
    "board": ([200,400,600,800,1000],[.05,.08,.11,.15,.19]),
    "blanket": ([200,400,600,800,1000],[.05,.08,.12,.18,.25]),
    "micro": ([200,400,600,800],[.023,.026,.031,.039]),
    "steel": ([30,1200],[45.,45.])}
STACKS = {
    "A": (["SK36","JM26","blanket"], [(20,65),(25,115),(12,50)]),
    "B": (["JM26","board","micro"], [(25,115),(10,50),(10,50)]),
    "C": (["board","blanket"], [(25,100),(12,50)]),
    "D": (["JM26","micro"], [(25,115),(10,50)])}
LIMITS = {"JM26":1430., "board":1000., "blanket":1000., "micro":1000.}
# No continuous-use rating assumed for SK36: all A geometries can be rejected
# independently if the shell or another temperature exceeds its threshold.
SIGMA = 5.670374419e-8

def propagate(cold, drop_integral, material):
    xs,ks = CURVES[material]
    grid = np.unique([0,*xs,5000])
    k = np.interp(grid,xs,ks)
    grad = np.diff(k)/np.diff(grid)
    area = np.r_[0,np.cumsum(np.diff(grid)*(k[1:]+k[:-1])/2)]
    j = np.clip(np.searchsorted(grid,cold,side="right")-1,0,len(grad)-1)
    d = cold-grid[j]
    integral = area[j]+k[j]*d+.5*grad[j]*d*d+drop_integral
    j = np.clip(np.searchsorted(area,integral,side="right")-1,0,len(grad)-1)
    delta = integral-area[j]
    return grid[j]+2*delta/(k[j]+np.sqrt(k[j]**2+2*grad[j]*delta))

def solve_batch(layers, mm, h=8., emissivity=.8, contact=500.):
    widths = np.column_stack((mm,np.full(len(mm),1.5)))/1000.
    materials = layers+["steel"]
    def trace(ts):
        q = h*(ts-30)+emissivity*SIGMA*((ts+273.15)**4-303.15**4)
        t = ts
        face = {}
        for j in reversed(range(len(materials))):
            t = propagate(t,q*widths[:,j],materials[j])
            face[materials[j]] = t
            if j: t = t+q/contact
        return q,face
    lo = np.full(len(mm),30.)
    hi = np.full(len(mm),1200.)
    for _ in range(40):
        mid=(lo+hi)/2
        _,faces=trace(mid)
        too_hot=faces[layers[0]]>1200
        lo,hi=np.where(too_hot,lo,mid),np.where(too_hot,mid,hi)
    ts=(lo+hi)/2
    q,faces=trace(ts)
    assert np.max(np.abs(faces[layers[0]]-1200))<2e-5
    return q,ts,faces

def thermal_search():
    summary=[]
    for label,(layers,bounds) in STACKS.items():
        grid=np.array([x for x in itertools.product(*(range(lo,hi+1) for lo,hi in bounds))
                       if sum(x)+1.5<=200],dtype=int)
        passed=0; minimum=np.inf; min_design=None; max_flux=0.
        with gzip.open(ROOT/f"thermal_{label}.csv.gz","wt",newline="") as f:
            writer=csv.writer(f)
            writer.writerow([n+"_mm" for n in layers]+["shell_C","q_W_m2"]+
                            [n+"_hot_C" for n in layers]+["thermal_pass"])
            for point in np.array_split(grid,max(1,len(grid)//8000)):
                q,ts,face=solve_batch(layers,point)
                ok=ts<=80
                for m in layers:
                    if m in LIMITS: ok &= face[m]<=LIMITS[m]
                best=ts.argmin()
                if ts[best]<minimum:minimum,min_design=ts[best],point[best].tolist()
                passed+=int(ok.sum());max_flux=max(max_flux,q.max())
                vals=np.column_stack((point,ts,q,*[face[m] for m in layers],ok))
                for row in vals:
                    n=len(layers)
                    writer.writerow([int(v) for v in row[:n]]+[round(v,7) for v in row[n:-1]]+[int(row[-1])])
        summary.append(dict(stack=label,designs=len(grid),thermal_pass=passed,
                            lowest_shell_C=minimum,lowest_shell_design_mm="/".join(map(str,min_design)),
                            maximum_q_W_m2=max_flux))
        print(summary[-1],flush=True)
    with (ROOT/"thermal_summary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)

if __name__=="__main__":thermal_search()
