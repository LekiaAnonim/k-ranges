import numpy as np
import pandas as pd

archive = "/scratch/lekia.p/k-ranges/results/minimal/Burke_H2_group.npz"
parameters = "/scratch/lekia.p/k-ranges/results/parameters/parameters.csv"

with np.load(archive) as data:
    rows = data["parameter_rows"]

table = pd.read_csv(parameters)
print(table.iloc[rows][["key", "kind", "allowed_low", "allowed_high"]].to_string(index=False))