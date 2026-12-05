"""Reproduce the Python-only study from the folder containing this script.
Install requirements first. Use --workers 1 on memory-constrained machines.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=4)
    args=p.parse_args()
    if args.workers<1:p.error("--workers must be at least 1")
    root=Path(__file__).resolve().parent
    env=os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    steps=[["stack_b/study.py"],["stack_b/verify_physics.py"],["stack_b/analyze.py"],
           ["screen.py"],["structural.py","B"],["structural.py","D"],
           ["check_models.py"],["check_classification.py"],["tradeoffs.py"],["benchmarks.py"],["check_restraint.py"],
           ["full_B.py","--workers",str(args.workers)],["report.py"]]
    for step in steps:
        print("Running",*step,flush=True)
        subprocess.run([sys.executable,*step],cwd=root,env=env,check=True)
if __name__=="__main__":main()
