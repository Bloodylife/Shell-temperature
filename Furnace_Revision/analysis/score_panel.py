from pathlib import Path
import argparse
import numpy as np
import pandas as pd
def score(data):
    results=[]
    for keys,g in data.loc[data.split=='holdout'].groupby(['run_id','panel_id','grade','channel','unit']):
        g=g.sort_values('time_s')
        v=g[['time_s','observed','predicted']].to_numpy(dtype=float)
        if len(g)<2 or not np.isfinite(v).all() or np.any(np.diff(v[:,0])<=0):
            raise ValueError(f'Invalid times or unpaired readings in {keys}')
        t,y,p=v.T;e=p-y;im=np.argmax(y);ip=np.argmax(p)
        results.append(dict(zip(['run_id','panel_id','grade','channel','unit'],keys),n=len(t),bias=e.mean(),RMSE=np.sqrt((e**2).mean()),MAE=abs(e).mean(),peak_difference=p[ip]-y[im],peak_time_difference_s=t[ip]-t[im],observed_peak_at_endpoint=im in (0,len(t)-1),predicted_peak_at_endpoint=ip in (0,len(t)-1)))
    if not results:raise ValueError('No holdout data present')
    return pd.DataFrame(results)
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('paired',type=Path);parser.add_argument('output',type=Path)
    a=parser.parse_args();score(pd.read_csv(a.paired)).to_csv(a.output,index=False)
