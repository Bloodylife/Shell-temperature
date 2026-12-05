"""Run the reference-data expansion from the included nominal simulation library."""
import argparse
import os
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse-new-fe",action="store_true",help="reuse the packaged 512 FE results")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    env = os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    stages = [] if args.reuse_new_fe else [["extend_fe.py"]]
    stages.extend([["retrain.py","--grid"],["retrain.py"],["audit_retraining.py"],["lead_FE.py"]])
    for stage in stages:
        print("Running", *stage, flush=True)
        subprocess.run([sys.executable,*stage],cwd=root,env=env,check=True)


if __name__ == "__main__":
    main()

