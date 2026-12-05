"""Query a fitted material assembly using integer layer thicknesses (hot to cold)."""
import argparse
import json
import joblib
import numpy as np
from retrain import OUT, STACKS, TARGETS, cases, load_materials, thermal_features, direct, acceptable


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stack",choices=STACKS)
    p.add_argument("grades",help="Slash-separated grade IDs, e.g. JM23/board/micro")
    p.add_argument("mm",type=int,nargs="+")
    a = p.parse_args()
    grades = tuple(a.grades.split("/"))
    bounds = STACKS[a.stack][1]
    if grades not in cases(a.stack) or len(a.mm)!=len(bounds):
        p.error("Specify a modeled grade combination and one thickness per layer.")
    if sum(a.mm)+1.5>200 or any(not lo<=x<=hi for x,(lo,hi) in zip(a.mm,bounds)):
        p.error("Dimensions are outside the studied integer grid.")
    mm = np.array([a.mm])
    limits = load_materials()
    models = joblib.load(OUT/"models.joblib")
    prediction = models["thermal",a.stack,a.grades].predict(thermal_features(grades,mm))[0]
    exact = direct(grades,mm)
    result = {"ML":dict(zip(TARGETS,prediction)), "direct_steady":dict(zip(TARGETS,exact[0])),
              "direct_thermal_pass":bool(acceptable(grades,exact,limits)[0])}
    key = ("stress",a.stack,a.grades)
    if key in models:
        stress = models[key].predict(mm)[0]
        result.update(predicted_peak_MPa=stress,predicted_cold_strength_ratio=1.5/stress)
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()

