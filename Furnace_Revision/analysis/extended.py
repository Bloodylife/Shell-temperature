from pathlib import Path
import itertools,sys,time
from unittest.mock import patch
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from threadpoolctl import threadpool_limits
import joblib
OUT=Path(__file__).resolve().parent
project=next(p for p in (Path.cwd()/'Python_Furnace',Path.cwd()/'Furnace_Retrained_Project',OUT.parent.parent/'Furnace_Retrained_Project') if (p/'retrain.py').exists())
sys.path.insert(0,str(project))
from retrain import load_materials,grid_points,cases,STACKS,CURVES,direct,acceptable,thermal_features
from screen import propagate,SIGMA
from stack_b import study as fe
limits=load_materials()
def save(name,rows):
    pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False)
def cycles():
    for grade,rho in [('JM23',480.),('JM26',800.)]:
        for dwell in [1,5]:
            ends=[0];hot=[30];period=44640+dwell*3600
            for cycle in range(8):
                ends.extend(cycle*period+np.array([14040,21240,44640,period]));hot.extend([1200,1200,30,30])
            x,k=CURVES[grade]
            with patch.multiple(fe,TK=[x,*fe.TK[1:]],KV=[k,*fe.KV[1:]],RHO=[rho,*fe.RHO[1:]],ENDS=ends,HOT=hot):
                w,m=fe.mesh(np.array([98,50,50,1.5])/1000,.002)
                times,temps=fe.temperatures(w,m,120,500.,8.,.8,1.)
                board=[];shell=[]
                i=np.flatnonzero(m==1)[0]
                for v in temps:
                    half,g=fe.conduction(v,w,m,500.,1.)
                    board.append(v[i]+half[i]*g[i-1]*(v[i-1]-v[i]))
                    shell.append(brentq(lambda t:(v[-1]-t)/half[-1]-fe.exterior_heat(t,8,.8),0,1500))
                b=np.array(board);s=np.array(shell);q=fe.exterior_heat(s,8,.8)
                rows=[]
                for j in range(8):
                    mask=(times>=j*period)&(times<=(j+1)*period);t=times[mask];v=b[mask];sh=s[mask]
                    above=(v>1000).astype(float);frac=above[:-1].copy();cross=above[:-1]!=above[1:]
                    cut=(1000-v[:-1][cross])/np.diff(v)[cross];frac[cross]=np.where(above[:-1][cross],cut,1-cut)
                    rows.append(dict(grade=grade,dwell_h=dwell,cycle=j+1,start_board_C=v[0],start_shell_C=sh[0],peak_board_C=max(v),peak_shell_C=max(sh),end_board_C=v[-1],end_shell_C=sh[-1],hours_above_1000=np.dot(np.diff(t),frac)/3600,shell_energy_kWh_m2=np.trapezoid(q[mask],t)/3.6e6,end_to_start_field_max_change_C=abs(temps[mask][-1]-temps[mask][0]).max()))
                save(f'cycles_{grade}_{dwell}h',rows)
                print(grade,dwell,rows[-1],flush=True)
def corners():
    names=['h','eps','hc','brick_mm','board_mm','panel_mm','brick_k_factor','board_k_factor','panel_k_factor']
    center=[8,.8,500,98,50,50,1,1,1]
    bounds=[(6,12),(.6,.9),(200,2000),(97,99),(49,51),(48.5,51.5),(.85,1.15),(.85,1.15),(.85,1.15)]
    rows=list(itertools.product(*bounds))+[center]; labels=['corner']*512+['nominal']
    for i,name in enumerate(names):
        for edge in bounds[i]:
            row=center.copy(); row[i]=edge;rows.append(row);labels.append(name)
    fr=pd.DataFrame(rows,columns=names);a=fr.to_numpy()
    for grade in ['JM23','JM26']:
        def trace(ts):
            q=a[:,0]*(ts-30)+a[:,1]*SIGMA*((ts+273.15)**4-303.15**4)
            t=propagate(ts,q*.0015,'steel')
            face={}
            for i,mat in reversed(list(enumerate([grade,'board','micro']))):
                t=propagate(t+q/a[:,2],q*a[:,3+i]/1000/a[:,6+i],mat);face[mat]=t
            return t,q,face
        lo=np.full(len(fr),30.);hi=np.full(len(fr),1200.)
        for _ in range(45):
            ts=(lo+hi)/2;hot,_,_=trace(ts);lo,hi=np.where(hot<1200,ts,lo),np.where(hot<1200,hi,ts)
        hot,q,face=trace(ts);assert abs(hot-1200).max()<1e-6
        d=fr.assign(grade=grade,scenario=labels,shell_C=ts,flux_W_m2=q,board_C=face['board'],panel_C=face['micro'])
        d.to_csv(OUT/f'uncertainty_{grade}.csv',index=False)
        assert abs(d.loc[512,'board_C']-direct((grade,'board','micro'),np.array([[98,50,50]]))[0,2])<1e-4
def screening():
    orig=pd.read_csv(project/'retrained/direct_grade_screen.csv').set_index(['stack','grades']);counts=[];pairs=[]
    for stack in STACKS:
        mm=grid_points(stack)
        for g in cases(stack):
            ts=80.;q=8*(ts-30)+.8*SIGMA*((ts+273.15)**4-303.15**4)
            t=propagate(ts,q*.0015,'steel')
            for i in reversed(range(len(g))): t=propagate(t+q/500,q*mm[:,i]/1000,g[i])
            shell_accept=int((t>=1200).sum());p=int(orig.loc[(stack,'/'.join(g)),'thermal_pass'])
            assert shell_accept>=p
            counts.append(dict(stack=stack,grades='/'.join(g),total=len(mm),shell_pass=shell_accept,full_pass=p,false_admissions=shell_accept-p))
            if stack in ['B','D'] and g[0]=='JM23' and g[-1]=='micro':
                for total in [140,150,160,165]:
                    sel=mm[mm.sum(axis=1)==total];y=direct(g,sel);ok=acceptable(g,y,limits)
                    for mode,mask in [('all',np.ones(len(y),bool)),('eligible',ok)]:
                        if not mask.any():continue
                        j=np.flatnonzero(mask)[np.argmin(y[mask,0])]
                        pairs.append(dict(stack=stack,lining_mm=total,selection=mode,design_mm='/'.join(map(str,sel[j])),flux_W_m2=y[j,0],shell_C=y[j,1],layer2_hot_C=y[j,2],eligible=ok[j]))
    save('shell_screen',counts);save('equal_thickness',pairs)
    d=pd.read_csv(project/'retrained/thermal_test.csv.gz'); sub=d[d['stack']=='B'];aud=[]
    for col,limit,width in [('shell_C',80,2),('layer2_hot_C',1000,10),('layer3_hot_C',1000,10)]:
        z=sub[abs(sub[col]-limit)<=width];delta=z['pred_'+col]-z[col]
        aud.append(dict(output=col,threshold=limit,band=width,n=len(z),RMSE=np.sqrt(np.mean(delta**2)),max_abs=abs(delta).max(),false_pass=int(((z[col]>limit)&(z['pred_'+col]<=limit)).sum()),false_reject=int(((z[col]<=limit)&(z['pred_'+col]>limit)).sum())))
    save('heldout_thresholds',aud)
    g=('JM23','board','micro');z=sub[sub.grades=='/'.join(g)];mm=z[['layer1_mm','layer2_mm','layer3_mm']].values
    model=joblib.load(project/'retrained/models.joblib')[('thermal','B','/'.join(g))]
    runs=[]
    with threadpool_limits(1):
        for j in range(12):
            for method in (['direct','surrogate'] if j%2==0 else ['surrogate','direct']):
                start=time.perf_counter();y=direct(g,mm) if method=='direct' else model.predict(thermal_features(g,mm));elapsed=time.perf_counter()-start
                if j:runs.append(dict(method=method,repeat=j,batch=len(mm),elapsed_s=elapsed))
    save('timings',runs)
if __name__=='__main__':
    if sys.argv[1]=='cycles':cycles()
    else:corners();screening()

