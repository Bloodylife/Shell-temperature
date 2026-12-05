"""Generate new nominal transient and FE data on unseen B and D geometries."""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from structural import solve_point
from retrain import grid_points, ROOT, OUT


def compute(args):
    stack, mm, group = args
    return {"stack": stack, "cohort": group, **solve_point(stack, mm)}


def main():
    jobs = []
    for i, stack in enumerate("BD"):
        dims = ["t_ifb","t_board","t_micro"] if stack=="B" else ["t_ifb","t_micro"]
        files = (["stack_b/python_fv_fe_results.csv","direct_B.csv","B_all_thermal_candidates_FE.csv"]
                 if stack=="B" else ["direct_D.csv"])
        seen = set(map(tuple, pd.concat([pd.read_csv(ROOT/p)[dims] for p in files]).to_numpy()))
        pool = np.array([mm for mm in grid_points(stack) if tuple(mm) not in seen])
        rng = np.random.default_rng(401601+i)
        sample = pool[rng.choice(len(pool),256,replace=False)]
        jobs.extend((stack, tuple(mm), "external_numerical_check" if j>=192 else "development")
                    for j,mm in enumerate(sample))
    with ProcessPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(compute,jobs,chunksize=4))
    pd.DataFrame(results).to_csv(OUT/"new_FE_cases.csv",index=False)
    print(len(results), "new FE simulations", flush=True)


if __name__ == "__main__":
    main()

