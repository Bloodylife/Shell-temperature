"""Create Figure 4 from exported solver tables. Use the COMSOL folder in Online Resource 1."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def read_export(path):
    with Path(path).open(encoding="utf-8-sig") as f:
        lines=[r for r in f if r.strip()]
    header=next(i for i,r in enumerate(lines) if r.startswith("% time_s,"))
    return {k:np.asarray(v,dtype=float) for k,v in zip(lines[header][2:].strip().split(","),zip(*csv.reader(lines[header+1:])))}

def make_figure(folder,destination):
    folder=Path(folder)
    with (folder/"python_cycle.csv").open(encoding="utf-8-sig") as f:
        rows=list(csv.DictReader(f))
    py={k:np.array([float(r[k]) for r in rows]) for k in rows[0]}
    base=read_export(folder/"JM23_cycle_probes.csv")
    joint=read_export(folder/"JM23_cycle_joint_seam.csv")
    refined=read_export(folder/"JM23_cycle_joint_fine_seam.csv")
    ctrl=read_export(folder/"JM23_cycle_split_seam.csv")
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.labelsize":8,"legend.fontsize":7,"axes.spines.top":False,"axes.spines.right":False,"ps.fonttype":42})
    fig,ax=plt.subplots(2,2,figsize=(174/25.4,4.65),sharex=True)
    for a in ax.flat:
        for v in [3.9,5.9,12.4]: a.axvline(v,color="0.77",lw=.55,ls=":")
        a.set_xlim(0,17.4);a.set_xticks([0,4,8,12,16])
    tx=base["time_s"]/3600
    blue="#155b78"; red="#ab4a2a"
    def plot(a,x,y,label,style,color):
        a.plot(x,y,style,lw=1.5,color=color,label=label)
    plot(ax[0,0],tx,base["shell_C"],"COMSOL","-",blue)
    plot(ax[0,0],py["time_s"]/3600,py["shell_C"],"Python","--",red)
    ax[0,0].set_ylabel("Shell temperature / °C")
    plot(ax[0,1],tx,base["brick_max_MPa"],"COMSOL domain maximum","-",blue)
    plot(ax[0,1],py["time_s"]/3600,py["peak_brick_tensile_MPa"],"Python cell-centre maximum","--",red)
    ax[0,1].set_ylabel("Brick tension / MPa")
    plot(ax[1,0],joint["time_s"]/3600,joint["gap_x1mm_um"],"Central mesh","-",blue)
    plot(ax[1,0],refined["time_s"]/3600,refined["gap_x1mm_um"],"Fine mesh","--",red)
    ax[1,0].set_ylabel("Seam opening at x = 1 mm / µm")
    plot(ax[1,1],ctrl["time_s"]/3600,ctrl["brick_1mm_from_tip_MPa"],"Bonded control","-",blue)
    plot(ax[1,1],joint["time_s"]/3600,joint["brick_1mm_from_tip_MPa"],"Frictionless joint","--",red)
    ax[1,1].set_ylabel("Local principal stress / MPa")
    for a,t in zip(ax.flat,["a   Bonded wall","b   Bonded wall","c   Frictionless joint","d   Fixed point (97, 49) mm"]):
        a.set_title(t,loc="left",fontsize=8.5,fontweight="bold");a.legend(frameon=False,loc="best")
    for a in ax[1]:a.set_xlabel("Time / h")
    fig.subplots_adjust(left=.105,right=.98,top=.94,bottom=.10,wspace=.32,hspace=.28)
    for fmt in ["png","eps"]: fig.savefig(Path(destination)/("Fig4."+fmt),dpi=1200)
    plt.close(fig)
if __name__=="__main__":
    folder=Path(__file__).resolve().parent
    make_figure(folder/"data",folder)

