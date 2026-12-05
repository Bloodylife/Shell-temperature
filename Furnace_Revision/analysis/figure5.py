from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
O=Path(__file__).resolve().parent
fig,ax=plt.subplots(1,2,figsize=(6.85,3.0),layout='constrained')
d=pd.read_csv(O/'external_points.csv')
for i,(key,g) in enumerate(d.groupby('group',sort=False)):
    name=['Fibre furnace','Brick furnace'][i]
    ax[0].plot(g.minute,g.observed_C,['o','^'][i],mfc='white',mec='black',ms=3,label=name+' data')
    ax[0].plot(g.minute,g.predicted_C,['-','--'][i],color='black',lw=1,label=name+' model')
ax[0].set(xlabel='Heating time / min',ylabel='Temperature at 40 mm / °C',title='a   Castable heating test')
ax[0].legend(frameon=False,fontsize=7)
for x,grade in enumerate(['JM23','JM26']):
    d=pd.read_csv(O/f'uncertainty_{grade}.csv')
    c=d[d.scenario=='corner'].board_C
    nom=d[d.scenario=='nominal'].board_C.iloc[0]
    ax[1].errorbar(x,nom,yerr=[[nom-c.min()],[c.max()-nom]],fmt='ko',capsize=6)
    for y in [c.min(),c.max()]:ax[1].annotate(f'{y:.0f}',(x,y),xytext=(7,0),textcoords='offset points',fontsize=8,va='center')
ax[1].axhline(1000,color='0.35',ls='--',lw=1);ax[1].set(xticks=[0,1],xticklabels=['JM23','JM26'],xlim=(-.4,1.55),ylim=(885,1105),ylabel='Board hot-side temperature / °C',title='b   Equilibrium scenarios')
for a in ax:a.title.set_fontsize(10);a.tick_params(labelsize=8)
plt.rcParams['ps.fonttype']=42
fig.savefig(O/'Fig5.png',dpi=750);fig.savefig(O/'Fig5.eps');plt.close(fig)
