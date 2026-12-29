"""Run after goldflow demo. Optional argument selects another result directory."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(sys.argv[1] if len(sys.argv) > 1 else "outputs/synthetic_demo")
for row in pd.read_csv(root / "summary.csv").itertuples():
    folder = root / "scenarios" / row.scenario
    reach = pd.read_csv(folder / "accumulation.csv")
    with np.load(folder / "trajectories.npz", allow_pickle=False) as samples:
        print(row.scenario, samples["xy"].shape, "frames × parcels × coordinates")
    assert np.isclose(reach.mass_kg.sum(), row.resting_kg)
    print(reach.nlargest(3, "kg_per_m")[["reach", "mass_kg", "kg_per_m"]].to_string(index=False))
