"""Transfer of a fitted effective heated-face coefficient across two published furnace exposures.
Coordinates refer to p.1048, 396 x 612 pt PDF page, crop (50,342)-(350,450) pt, rendered at 5 px/pt.
Open circle centres manually read, rounded to nearest pixel; omit obscured markers.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import solve_banded
from scipy.optimize import minimize_scalar
OUT=Path(__file__).resolve().parent
pts={'fit_fibre':[(76,467),(105,466),(134,458),(162,444),(190,421),(218,392),(246,360),(275,328),(304,295),(332,262),(360,231),(388,199),(416,170),(445,146)],
     'heldout_brick':[(925,475),(955,474),(983,466),(1011,454),(1040,433),(1069,407),(1097,378),(1125,346),(1153,314),(1182,283),(1211,251),(1239,221),(1268,193),(1297,166),(1326,139),(1354,114),(1382,91),(1411,68),(1440,45),(1468,25)]}
def simulate(h,initial,dx=.001,dt=5):
    # Cell-centred backward Euler with half-cell resistance at each Robin boundary.
    n=round(.152/dx);dx=.152/n;k=.9;cap=2085*1000*dx/dt
    hot=1/(1/h+dx/(2*k));cold=1/(1/10+dx/(2*k));g=k/dx
    ab=np.zeros((3,n));ab[0,1:]=ab[2,:-1]=-g;ab[1]=cap+2*g
    ab[1,0]=cap+g+hot;ab[1,-1]=cap+g+cold
    x=(np.arange(n)+.5)*dx;T=np.full(n,initial);t=np.arange(0,3600+dt,dt);probe=[initial]
    for sec in t[1:]:
        m=np.sqrt(sec/60);gas=initial+750*(1-np.exp(-.49*m))+22*m
        rhs=cap*T;rhs[0]+=hot*gas;rhs[-1]+=cold*initial
        T=solve_banded((1,1),ab,rhs,check_finite=False);probe.append(np.interp(.040,x,T))
    return t/60,probe
data=[]
for group,xy in pts.items():
    x0,y0,x60,y350=(58.5,522,627,22.5) if group.startswith('fit') else (909,523.5,1476.5,24.5)
    for x,y in xy:data.append(dict(group=group,x_px=x,y_px=y,minute=60*(x-x0)/(x60-x0),observed_C=350*(y0-y)/(y0-y350)))
data=pd.DataFrame(data);cal=data[data.group=='fit_fibre']
# Initial T estimated from each published near-horizontal baseline before heating reaches 40 mm.
def prediction(h,z,dx=.001,dt=5):
    grid,vals=simulate(h,z.observed_C.iloc[0],dx,dt)
    return np.interp(z.minute,grid,vals)
fit=minimize_scalar(lambda h:np.mean((prediction(h,cal)-cal.observed_C)**2),bounds=(2,2000),method='bounded')
h=fit.x;assert fit.success
metrics=[]
for group,z in data.groupby('group',sort=False):
    y=prediction(h,z);fine=prediction(h,z,.0005,2.5);data.loc[z.index,'predicted_C']=y
    delta=(y-z.observed_C.to_numpy())[1:]
    metrics.append(dict(group=group,points=len(z)-1,fitted_front_W_m2K=h,initial_C=z.observed_C.iloc[0],bias_C=np.mean(delta),RMSE_C=np.sqrt(np.mean(delta**2)),MAE_C=np.mean(abs(delta)),max_abs_C=max(abs(delta)),last_error_C=delta[-1],window_peak_time_error_min=z.minute.iloc[np.argmax(y)]-z.minute.iloc[np.argmax(z.observed_C)],refinement_max_change_C=max(abs(y-fine))))
data.to_csv(OUT/'external_points.csv',index=False)
pd.DataFrame(metrics).to_csv(OUT/'external_errors.csv',index=False)
print(pd.DataFrame(metrics).to_string(index=False))

