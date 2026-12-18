"""Write the step 8.1 results (largest group and start point) of the three mechanisms to group.json."""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, "/Users/lekiaprosper/CoMoChEng/Research_question/Rate_inference_campaign/k_ranges")
from minimal import problem as pr, core, job
OUT = job.OUT
names = ["Burke H2", "Glarborg 2018", "GRI-Mech 3.0"]
result = {"mechanisms": [], "measurements": []}
meas = None
for name in names:
    d = np.load(OUT / f"{core.core_file(name).stem}_group.npz")
    p = pr.problem_of(name, d["parameter_rows"], d["measurement_rows"])
    miss, group = d["miss"], d["group"].astype(bool)
    fits = np.isfinite(miss) & (np.abs(miss) <= p.u)
    assert np.array_equal(fits, group), name
    rows = []
    for i, r in enumerate(d["parameter_rows"]):
        e = p.parameters.loc[r]
        rows.append({"row": int(r), "key": e["key"], "kind": e["kind"], "anchor": None if pd.isna(e["anchor_K"]) else float(e["anchor_K"]),
                     "published": float(p.published[i]), "start": float(d["start"][i]),
                     "low": float(p.low[i]), "high": float(p.high[i])})
    result["mechanisms"].append({"name": name, "parameters": rows, "history": [int(h) for h in d["history"]],
                                 "group": int(group.sum()), "measurements": int(len(miss))})
    if meas is None:
        meas = p.measurements.reset_index()
        cols = {"file": meas["file"], "index": meas["index"], "T": meas["temperature_K"], "p_atm": meas["pressure_Pa"] / 101325.0, "source": meas["source"]}
        meas = pd.DataFrame(cols); meas["row"] = d["measurement_rows"]
    meas[name] = miss / p.u
result["measurements"] = json.loads(meas.to_json(orient="records"))
json.dump(result, open(sys.argv[1], "w"), indent=1)
for m in result["mechanisms"]:
    print(m["name"], m["group"], m["history"], len(m["parameters"]), sorted({x["kind"] for x in m["parameters"]}))
print(meas.head(3)); print(meas[names].isna().sum().to_dict()); print(meas.file.nunique(), "files", meas.source.nunique(), "sources")
