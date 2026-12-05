"""Reproduce the article figures and central JM23 cycle history using the enclosed project."""
from pathlib import Path
import sys
from unittest.mock import patch
import inspect
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
base=Path(__file__).resolve().parent
project=base/"Furnace_Retrained_Project"
if not project.is_dir(): project=Path.cwd()/"Python_Furnace"
sys.path.insert(0,str(project))
from retrain import load_materials,CURVES
from stack_b import study as fe
data=project/"retrained"
plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.linewidth":.8,"ps.fonttype":42,"pdf.fonttype":42})
def save(fig,i):
    width,height=fig.get_size_inches()
    fig.set_size_inches(174/25.4,height*(174/25.4)/width)
    fig.savefig(base/f"Fig{i}.png",dpi=1200)
    fig.savefig(base/f"Fig{i}.eps")
    plt.close(fig)
def axes(ax,x,y):
    ax.set_xlabel(x); ax.set_ylabel(y)
    ax.tick_params(direction="in",top=True,right=True)
prof=pd.read_csv(data/"lead_profiles.csv")
fig,ax=plt.subplots(figsize=(5.65,2.7),layout="constrained")
for brick,style in [("JM23","-"),("JM26","--")]:
    group=prof[prof.brick==brick].sort_values("x_mm",kind="stable")
    ax.plot(group.x_mm,group.temperature_C,style,c="black",lw=1.6,label=brick)
for x in [98,148,198]: ax.axvline(x,color=".5",ls=":",lw=.85)
for x,t in [(45,"Brick"),(123,"Board"),(173,"Panel")]:ax.text(x,55,t,ha="center",fontsize=8)
ax.set(xlim=(0,201),ylim=(0,1260));ax.legend(frameon=False,loc="upper right")
axes(ax,"Depth from hot face/mm","Temperature/°C");save(fig,1)
load_materials()
# Record the maximum across brick element centres at each time, retaining the original stress operator.
src=inspect.getsource(fe.stresses)
start=src.index("        if return_field:",src.index("        principal ="))
src=src[:start]+'        envelope = np.maximum(envelope,principal)\n'+src[start:]
src=src.replace("    peak = (0.,0,0,0)","    envelope = np.zeros(len(times))\n    peak = (0.,0,0,0)")
src=src.replace("    value,t,col,row = peak","    return envelope / 1e6\n    value,t,col,row = peak")
scope=vars(fe).copy()
exec(src,scope)
t,k=CURVES["JM23"]
with patch.object(fe,"TK",[t,*fe.TK[1:]]),patch.object(fe,"KV",[k,*fe.KV[1:]]),patch.object(fe,"RHO",[480.,*fe.RHO[1:]]):
    w,mat=fe.mesh(np.array([98,50,50,1.5])/1000,.002)
    times,temp=fe.temperatures(w,mat,120,500.,8.,.8,1.)
    stress=scope["stresses"](w,mat,times,temp,24,1.,False)
    result=[]
    for ti,temp_row,sig in zip(times,temp,stress):
        half,g=fe.conduction(temp_row,w,mat,500.,1.)
        shell=brentq(lambda x:(temp_row[-1]-x)/half[-1]-fe.exterior_heat(x,8,.8),0,1500)
        faces=[]
        for idx in [np.flatnonzero(mat==1)[0],np.flatnonzero(mat==2)[0]]:
            flux=g[idx-1]*(temp_row[idx-1]-temp_row[idx])
            faces.append(temp_row[idx]+flux*half[idx])
        result.append([ti,np.interp(ti,fe.ENDS,fe.HOT),*faces,shell,sig])
hist=pd.DataFrame(result,columns=["time_s","prescribed_hot_C","board_hot_C","panel_hot_C","shell_C","peak_brick_tensile_MPa"])
hist.to_csv(base/"JM23_B_cycle.csv",index=False)
assert abs(hist.peak_brick_tensile_MPa.max()-2.1013823996)<1e-6
print(hist[hist.time_s.isin([21240,44640])].to_string(index=False));print(hist.max().to_dict())
fig,(a,b)=plt.subplots(2,1,figsize=(5.7,3.95),sharex=True,layout="constrained",gridspec_kw={"height_ratios":[1.4,1]})
for name,label,style in [("prescribed_hot_C","Hot face","-"),("board_hot_C","Board hot side","--"),("panel_hot_C","Panel hot side","-."),("shell_C","Outer shell",":")]:
    a.plot(hist.time_s/3600,hist[name],style,c="black",label=label,lw=1.35)
a.legend(frameon=False,fontsize=7.8,loc="upper right",ncols=2);a.set_ylabel("Temperature/°C")
b.plot(hist.time_s/3600,stress,c="black",lw=1.45)
b.axhline(1/1.5,ls="--",color=".45",lw=1)
for ax in [a,b]:
    for ti in fe.ENDS[1:-1]:ax.axvline(ti/3600,color=".6",ls=":",lw=.8)
    ax.tick_params(direction="in",top=True,right=True);ax.set_xlim(0,17.4)
a.text(.015,.88,"a",transform=a.transAxes,fontweight="bold");b.text(.015,.84,"b",transform=b.transAxes,fontweight="bold")
axes(b,"Elapsed time/h","Peak brick tension/MPa");save(fig,2)
df=pd.read_csv(data/"lead_FE_scenarios.csv")
fig,(a,b)=plt.subplots(1,2,figsize=(6.2,2.65),layout="constrained")
for stack,style in [("B","ko-"),("D","ks--")]:
    part=df[df["stack"]==stack].set_index("scenario")
    a.plot([1,3,6],part.loc[["E 1 GPa","central","E 6 GPa"],"cold_strength_ratio"],style,label=f"Stack {stack}",ms=4)
    b.plot([800,1000,1200],part.loc[["cp 800","central","cp 1200"],"peak_tension_MPa"],style,ms=4)
a.axhline(1.5,c=".4",ls=":",lw=1);a.set(ylim=(0,1.65),xticks=[1,3,6]);b.set(xticks=[800,1000,1200]);a.legend(frameon=False,fontsize=8,loc="center right")
axes(a,"Brick modulus/GPa","Cold strength ratio");axes(b,r"Brick heat capacity/J kg$^{-1}$ K$^{-1}$","Peak brick tension/MPa")
a.set_title("a",loc="left",fontweight="bold");b.set_title("b",loc="left",fontweight="bold")
save(fig,3)

