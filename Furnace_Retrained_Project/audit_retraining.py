"""Audit stored fits against direct results and evaluate sensitivity of the lead thermal case."""
import json
import joblib
import numpy as np
import pandas as pd
from screen import propagate
from retrain import (ROOT, OUT, STACKS, CURVES, TARGETS, load_materials, acceptable,
                     thermal_features, solve_batch)


def run():
    limits = load_materials()
    models = joblib.load(OUT/"models.joblib")
    thermal = pd.read_csv(OUT/"thermal_training.csv.gz")
    test = pd.read_csv(OUT/"thermal_test.csv.gz")
    fe = pd.read_csv(OUT/"structural_training.csv.gz")
    grid = pd.read_csv(OUT/"direct_grade_screen.csv")
    nominal = pd.read_csv(ROOT/"thermal_summary.csv").set_index("stack")
    assert len(models)==47 and len(thermal)==45000 and len(test)==6750
    for stack,(layers,bounds) in STACKS.items():
        group = thermal[thermal["stack"]==stack]
        cols = [f"layer{i+1}_mm" for i in range(len(layers))]
        assert group.groupby(cols).split.nunique().eq(1).all()
        g = grid[(grid["stack"]==stack)&(grid.grades=="/".join(layers))].iloc[0]
        assert g.thermal_pass == nominal.loc[stack,"thermal_pass"] and g.geometries == nominal.loc[stack,"designs"]
    for key,fitted in models.items():
        task,stack,code = key
        grades = code.split("/")
        cols = [f"layer{i+1}_mm" for i in range(len(grades))]
        if task=="thermal":
            part = test[test.grades==code]
            mm = part[cols].to_numpy()
            names = TARGETS[:len(grades)+1]
            y = fitted.predict(thermal_features(grades,mm))
            assert np.allclose(y,part[["pred_"+n for n in names]],rtol=1e-8,atol=1e-6)
            q,ts,faces = solve_batch(grades, mm)
            np.testing.assert_allclose(np.c_[q,ts,*[faces[g] for g in grades[1:]]],part[names],rtol=1e-8)
        else:
            part = fe[(fe["stack"]==stack)&(fe.split=="test")]
            assert part.fresh_test.sum()==64 and part.prior_test.sum()==30
            assert not fe[fe["stack"]==stack].duplicated(cols).any()
            assert np.allclose(fitted.predict(part[cols].to_numpy()),part.pred_peak_IFB_MPa)
    bands = []
    for stack,part in test.groupby("stack"):
        for name in TARGETS:
            clean = part.dropna(subset=[name])
            if not len(clean): continue
            error = clean["pred_"+name]-clean[name]
            bands.append((stack,name,len(clean),np.sqrt(np.mean(error**2)),abs(error).max()))
    pd.DataFrame(bands,columns=["stack","target","test_rows","RMSE","max_abs"]).to_csv(OUT/"pooled_thermal_errors.csv",index=False)
    prior = pd.read_csv(ROOT/"stack_b/literature_screen.csv")
    src = pd.read_csv(OUT/"added_sources.csv")
    old = pd.DataFrame({"source_id":[f"L{i+1:02d}" for i in range(len(prior))],"category":"original literature screen",
                        "title_or_topic":prior.iloc[:,0],"url":prior.iloc[:,1],"issuer_or_author":"",
                        "use_in_study":prior.iloc[:,2]})
    refs = pd.concat([src,old],ignore_index=True)
    assert refs.url.is_unique and len(refs)==60
    refs.to_csv(OUT/"source_index.csv",index=False)
    lead = grid.sort_values("pass_min_flux").iloc[0]
    grades = lead.grades.split("/")
    mm = np.array([[int(n) for n in lead.pass_min_flux_mm.split("/")]])
    data = []
    for scenario,params in [("reference",{}),("film 6",{"h":6}),("film 12",{"h":12}),
                           ("emissivity 0.6",{"emissivity":.6}),("contact 200",{"contact":200}),
                           ("contact 2000",{"contact":2000}),("k +15%",{}),("k -15%",{}),
                           ("linear upper k tail",{}),("JM26 at same dimensions",{})]:
        load_materials()
        case = list(grades)
        if scenario.startswith("k "):
            for g in case:
                t,k=CURVES[g]
                CURVES[g]=(t,k*(1.15 if "+" in scenario else .85))
        if scenario=="linear upper k tail":
            for g in case:
                t,k=CURVES[g]
                if t[-1]<1200:
                    k1200 = k[-1]+(1200-t[-1])*(k[-1]-k[-2])/(t[-1]-t[-2])
                    CURVES[g]=(np.r_[t,1200],np.r_[k,k1200])
        if scenario.startswith("JM26"): case[0]="JM26"
        q,ts,f=solve_batch(case,mm,**params)
        y=np.array([[q[0],ts[0],*[f[g][0] for g in case[1:]]]])
        data.append([scenario,"/".join(case),lead.pass_min_flux_mm,*y[0],bool(acceptable(case,y,limits)[0])])
    pd.DataFrame(data,columns=["scenario","grades","mm",*TARGETS,"thermal_pass"]).to_csv(OUT/"lead_sensitivity.csv",index=False)
    load_materials()
    profiles = []
    for brick in ["JM23","JM26"]:
        case = [brick,"board","micro"]
        q,ts,faces = solve_batch(case,mm)
        widths = np.r_[mm[0],1.5]
        boundary = np.r_[0,np.cumsum(widths)]
        for j,grade in enumerate(case+["steel"]):
            cold = ts[0] if j==3 else faces[(case+["steel"])[j+1]][0]+q[0]/500
            for dist in np.linspace(0,widths[j],41):
                temp = propagate(np.asarray([cold]),q*dist/1000,grade)[0]
                profiles.append([brick,grade,boundary[j+1]-dist,temp])
    pd.DataFrame(profiles,columns=["brick","grade","x_mm","temperature_C"]).to_csv(OUT/"lead_profiles.csv",index=False)
    print("Verified 47 serialized models, 6750 held-out heat balances, and all four nominal grid totals.")


if __name__=="__main__":
    run()

