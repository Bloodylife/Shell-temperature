"""Evaluate every thermally qualified B geometry with direct transient FV and 2D FE.
The run resumes from complete chunk files if interrupted. Prior direct solves are reused.
"""
import argparse
import csv
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
for var in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[var]="1"
from structural import ROOT, dimensions, load_grid, solve_point, passes_thermal
from stack_b import study

def read(path):
    with path.open(newline="") as f:return list(csv.DictReader(f))

def batch(job):
    points, dest=job
    tmp=dest.with_suffix(".tmp")
    rows=[solve_point("B",x) for x in points]
    study.write_rows(tmp,rows);tmp.replace(dest)
    return len(rows)

def run(workers):
    good={dimensions("B",r) for r in load_grid("B") if int(r["thermal_pass"])}
    reference=read(ROOT/"stack_b/python_fv_fe_results.csv")
    fields=list(reference[0])
    rows={}
    for r in reference+read(ROOT/"direct_B.csv"):
        x=tuple(int(float(r[k])) for k in study.NAMES)
        if x in good: rows[x]={k:r[k] for k in fields}
    todo=sorted(good-rows.keys())
    stamp=hashlib.sha256((ROOT/"stack_b/study.py").read_bytes()+(ROOT/"structural.py").read_bytes()
                         +json.dumps(todo).encode()).hexdigest()[:16]
    cache=ROOT/".checkpoints"/stamp
    cache.mkdir(exist_ok=True,parents=True)
    jobs=[]; chunks=[]
    for off in range(0,len(todo),32):
        path=cache/f"block_{off:05}.csv";chunks.append(path)
        if not path.exists():jobs.append((todo[off:off+32],path))
    if jobs:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for i,_ in enumerate(pool.map(batch,jobs,chunksize=1),1):
                if i%20==0:print("Completed",i,"of",len(jobs),"blocks",flush=True)
    for path in chunks:
        for r in read(path):
            x=tuple(int(float(r[k])) for k in study.NAMES)
            rows[x]=r
    assert set(rows)==good
    study.write_rows(ROOT/"B_all_thermal_candidates_FE.csv",[rows[k] for k in sorted(rows)])
    best=max(rows.values(),key=lambda r:float(r["SF_proxy"]))
    x=tuple(int(float(best[k])) for k in study.NAMES)
    fine=[dict(dx_m=dx,dt_s=dt,ny=ny,**solve_point("B",x,dx,dt,ny))
          for dx,dt,ny in [(.004,240,12),(.002,120,24),(.002,60,24),(.001,120,36)]]
    study.write_rows(ROOT/"B_best_ratio_refinement.csv",fine)
    print(len(rows),"thermally admissible geometries checked; highest ratio",best["SF_proxy"],x,flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--workers",type=int,default=4)
    run(p.parse_args().workers)
