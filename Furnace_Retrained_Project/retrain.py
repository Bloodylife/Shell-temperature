"""Retrain grade-specific furnace emulators and export a geometry-grouped test audit.
Run from the project with: python retrain.py. Use --grid for exhaustive grade screening.
"""
import argparse
import itertools
import json
import platform
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import scipy
import sklearn
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import PolynomialFeatures, StandardScaler
from threadpoolctl import threadpool_limits

from screen import ROOT, CURVES, STACKS, solve_batch
from structural_gp import DesignGaussianProcess

OUT = ROOT / "retrained"
SEED = 120326
BRICKS = ["JM26", "JM23", "JM26HD", "JM28", "JM30", "JM30HA"]
OPTIONS = {"JM26": BRICKS, "blanket": ["blanket", "blanket64", "blanket96"],
           "micro": ["micro", "micro1200"]}
TARGETS = ["flux_W_m2", "shell_C", "layer2_hot_C", "layer3_hot_C"]


def load_materials():
    data = pd.read_csv(OUT / "reference_data.csv")
    assert not data.duplicated(["grade", "property", "temperature_C"]).any()
    for grade, group in data[data.property == "conductivity"].groupby("grade"):
        group = group.sort_values("temperature_C")
        CURVES[grade] = (group.temperature_C.to_numpy(), group.value.to_numpy())
    limits = {}
    for grade, group in data.groupby("grade"):
        values = group.set_index("property").value
        for key in ("continuous_use", "classification"):
            if key in values.index:
                limits[grade] = values[key]
                break
    return limits


def cases(stack):
    return itertools.product(*(OPTIONS.get(g, [g]) for g in STACKS[stack][0]))


def acceptable(grades, y, limits):
    ok = y[:, 1] <= 80
    for j, grade in enumerate(grades):
        if grade in limits:
            ok &= (1200 if j == 0 else y[:, j+1]) <= limits[grade]
    return ok


def direct(grades, mm):
    flux, shell, face = solve_batch(list(grades), mm)
    return np.column_stack([flux, shell, *[face[g] for g in grades[1:]]])


def thermal_features(grades, mm):
    # Approximate resistances at fixed nominal layer temperatures supply smooth inputs.
    # They require only grade curves, dimensions and prescribed boundary conditions.
    ref_t = np.linspace(950, 350, len(grades))
    k = [np.interp(t, *CURVES[g]) for g, t in zip(grades, ref_t)]
    resistance = mm / (1000 * np.array(k))
    total = resistance.sum(axis=1) + 1/15 + len(grades)/500 + 0.0015/45
    return np.column_stack([mm, 1170/total, resistance[:, :-1]/total[:, None]])


def grid_points(stack):
    bounds = STACKS[stack][1]
    grid = np.array(list(itertools.product(*(range(a, b+1) for a,b in bounds))))
    return grid[grid.sum(axis=1) + 1.5 <= 200]


def full_grid():
    limits = load_materials()
    records = []
    for stack in STACKS:
        grid = grid_points(stack)
        for grades in cases(stack):
            passed, best_any, best_passing = 0, None, None
            for mm in np.array_split(grid, (len(grid)+7999)//8000):
                y = direct(grades, mm)
                ok = acceptable(grades, y, limits)
                passed += int(ok.sum())
                def best(mask, current):
                    if mask.any():
                        idx = np.flatnonzero(mask)[np.argmin(y[mask, 0])]
                        if current is None or y[idx, 0] < current[0]:
                            return (y[idx, 0], y[idx, 1], "/".join(map(str, mm[idx])))
                    return current
                best_any = best(np.ones(len(mm), bool), best_any)
                best_passing = best(ok, best_passing)
            records.append([stack, "/".join(grades), len(grid), passed, *best_any,
                            *(best_passing or [None]*3)])
        print("Direct grid complete", stack, flush=True)
    cols = ["stack", "grades", "geometries", "thermal_pass", "min_flux", "min_shell",
            "min_flux_mm", "pass_min_flux", "pass_min_shell", "pass_min_flux_mm"]
    pd.DataFrame(records, columns=cols).to_csv(OUT/"direct_grade_screen.csv", index=False)


def models():
    return {"cubic_ridge": make_pipeline(StandardScaler(), PolynomialFeatures(3, include_bias=False),
                                         StandardScaler(), Ridge(alpha=0.00001)),
            "quartic_ridge": make_pipeline(StandardScaler(), PolynomialFeatures(4, include_bias=False),
                                           StandardScaler(), Ridge(alpha=0.00001)),
            "extra_trees": ExtraTreesRegressor(n_estimators=48, random_state=SEED,
                                               max_features=1.0, n_jobs=1)}


def assign(n, rng):
    ix = rng.permutation(n)
    labels = np.full(n, "fit", dtype=object)
    labels[ix[:round(.15*n)]] = "test"
    labels[ix[round(.15*n):round(.30*n)]] = "tune"
    return labels


def train_case(key, X, y, split, names, records, winners, fitted):
    train, tune, test = [split == k for k in ["fit", "tune", "test"]]
    scales = np.maximum(np.std(y[train], axis=0), 1e-10)
    def measure(stage, family, actual, pred):
        for j, name in enumerate(names):
            error = pred[:,j] - actual[:,j]
            records.append([*key, stage, family, name, len(pred),
                            np.sqrt(np.mean(error**2)), mean_absolute_error(actual[:,j], pred[:,j]),
                            np.max(np.abs(error)), r2_score(actual[:,j],pred[:,j])])
    scores = {}
    candidates = models()
    if key[0] == "stress":
        candidates["space_filling_GP"] = DesignGaussianProcess()
    for family, model in candidates.items():
        model.fit(X[train], y[train] if y.shape[1]>1 else y[train,0])
        pred = model.predict(X[tune]).reshape(-1, y.shape[1])
        measure("tune",family,y[tune],pred)
        scores[family] = np.mean(np.sqrt(np.mean((pred-y[tune])**2,axis=0))/scales)
    winner = min(scores, key=scores.get)
    model = candidates[winner]
    model.fit(X[~test], y[~test] if y.shape[1]>1 else y[~test,0])
    fitted[key] = model
    pred = model.predict(X[test]).reshape(-1, y.shape[1])
    measure("test",winner,y[test],pred)
    winners.append([*key, winner, int(train.sum()), int(tune.sum()), int(test.sum()), scores[winner]])
    return pred


def design_frame(stack, grades, mm, split):
    result = pd.DataFrame(mm, columns=[f"layer{i+1}_mm" for i in range(mm.shape[1])])
    result.insert(0, "grades", "/".join(grades))
    result.insert(0, "stack", stack)
    result["split"] = split
    return result


def training():
    limits = load_materials()
    records, winners, fitted, thermal, stresses, predictions, comparisons = [],[],{},[],[],[],[]
    diagnostics = []
    for i, stack in enumerate(STACKS):
        rng = np.random.default_rng(SEED+i)
        grid = grid_points(stack)
        mm = grid[rng.choice(len(grid), 1000, replace=False)]
        split = assign(len(mm), rng)
        for grades in cases(stack):
            y = direct(grades, mm)
            names = TARGETS[:y.shape[1]]
            frame = design_frame(stack, grades, mm, split)
            frame[names] = y
            frame["direct_thermal_pass"] = acceptable(grades,y,limits)
            thermal.append(frame)
            test = split == "test"
            key = ("thermal",stack,"/".join(grades))
            pred = train_case(key, thermal_features(grades,mm), y, split, names, records,winners,fitted)
            out = frame.loc[test].copy()
            out[["pred_"+n for n in names]] = pred
            out["pred_thermal_pass"] = acceptable(grades,pred,limits)
            truth, estimate = out.direct_thermal_pass.to_numpy(),out.pred_thermal_pass.to_numpy()
            diagnostics.append([stack,key[2],len(out),truth.sum(),(estimate&~truth).sum(),(~estimate&truth).sum()])
            predictions.append(out)
        print("Thermal models fitted", stack,flush=True)
    for i, stack in enumerate("BD"):
        rng = np.random.default_rng(SEED+10+i)
        dims = ["t_ifb","t_board","t_micro"] if stack=="B" else ["t_ifb","t_micro"]
        paths = ([ROOT/"stack_b/python_fv_fe_results.csv",ROOT/"direct_B.csv",
                  ROOT/"B_all_thermal_candidates_FE.csv"] if stack=="B" else [ROOT/"direct_D.csv"])
        raw = pd.concat([pd.read_csv(p) for p in paths],ignore_index=True)
        extra = pd.read_csv(OUT/"new_FE_cases.csv")
        extra = extra[extra["stack"]==stack]
        reserve = set(map(tuple,extra.loc[extra.cohort=="external_numerical_check",dims].to_numpy()))
        raw = pd.concat([raw,extra],ignore_index=True)
        assert raw.groupby(dims).peak_IFB_MPa.agg(lambda x:x.max()-x.min()).max()<1e-7
        df = raw.drop_duplicates(dims).sort_values(dims).reset_index(drop=True)
        old = pd.read_csv(ROOT/("stack_b/holdout_predictions.csv" if stack=="B" else "D_holdout.csv"))
        keep = set(map(tuple,old[dims].drop_duplicates().to_numpy()))
        mm = df[dims].to_numpy()
        prior = np.array([tuple(row) in keep for row in mm])
        novel = np.array([tuple(row) in reserve for row in mm])
        qualified = ((df.T_shell <=80)&(df.T_micro_hot<=1000)).to_numpy(copy=True)
        if stack=="B": qualified &= (df.T_board_hot<=1000).to_numpy()
        split = np.full(len(df),"test", dtype=object)
        for value in (False,True):
            indices = np.flatnonzero((~prior)&(~novel)&(qualified==value))
            split[indices] = assign(len(indices),rng)
        grades = STACKS[stack][0]
        frame = design_frame(stack,grades,mm,split)
        frame["prior_test"] = prior
        frame["fresh_test"] = novel
        frame["direct_thermal_pass"] = qualified
        frame["peak_IFB_MPa"] = df.peak_IFB_MPa
        frame["SF_proxy"] = df.SF_proxy
        frame["pred_peak_IFB_MPa"] = np.nan
        frame["pred_SF_proxy"] = np.nan
        key = ("stress",stack,"/".join(grades))
        pred = train_case(key,mm,df[["peak_IFB_MPa"]].to_numpy(),split,["peak_IFB_MPa"],records,winners,fitted)[:,0]
        assert np.min(pred)>0
        frame.loc[split=="test","pred_peak_IFB_MPa"] = pred
        frame.loc[split=="test","pred_SF_proxy"] = 1.5/pred
        stresses.append(frame)
        for name,mask in [("all_test",frame.split=="test"),("previous_holdout",frame.prior_test),
                          ("fresh_FE_holdout",frame.fresh_test),
                          ("qualified_test",(frame.split=="test")&frame.direct_thermal_pass),
                          ("other_test",(frame.split=="test")&~frame.direct_thermal_pass)]:
            for target in ["peak_IFB_MPa","SF_proxy"]:
                delta = frame.loc[mask,"pred_"+target]-frame.loc[mask,target]
                old_rmse = np.nan
                if name=="previous_holdout":
                    before = old[old.target==target]
                    if len(before):
                        old_rmse = np.sqrt(np.mean((before.predicted-before.reference)**2))
                comparisons.append([stack,name,target,int(mask.sum()),np.sqrt(np.mean(delta**2)),old_rmse])
    def write(rows, columns, file):
        pd.DataFrame(rows,columns=columns.split()).to_csv(OUT/file,index=False)
    write(records,"task stack grades stage family target count RMSE MAE max_abs R2","metrics.csv")
    write(winners,"task stack grades winner fit tune test tune_mean_scaled_RMSE","winners.csv")
    write(diagnostics,"stack grades test_n direct_pass false_pass false_reject","test_classification.csv")
    write(comparisons,"stack subset target n retrained_RMSE earlier_RMSE","structural_comparison.csv")
    for blocks,name in [(thermal,"thermal_training.csv.gz"),(predictions,"thermal_test.csv.gz"),
                        (stresses,"structural_training.csv.gz")]:
        pd.concat(blocks,ignore_index=True).to_csv(OUT/name,index=False,float_format="%.11g")
    joblib.dump(fitted,OUT/"models.joblib",compress=3)
    version = dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,
                   scipy=scipy.__version__,sklearn=sklearn.__version__,joblib=joblib.__version__,seed=SEED)
    (OUT/"runtime.json").write_text(json.dumps(version,indent=2))
    print("Stored",len(fitted),"models",flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid",action="store_true",help="run the exhaustive direct thermal screen only")
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        if args.grid: full_grid()
        else: training()

