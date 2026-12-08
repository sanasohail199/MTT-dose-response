"""Create SIMULATED MTT plate readings for demonstration. Not real experimental data."""
import numpy as np
import pandas as pd

rng = np.random.default_rng(42)
doses = [0, 6.25, 12.5, 25, 50, 100, 200]          # concentration, uM
true_ic50 = {"compound_A": 60.0, "compound_B": 140.0}
rows = []
for compound, ic50 in true_ic50.items():
    for dose in doses:
        viability = 1 / (1 + (dose / ic50) ** 1.5)
        for replicate in (1, 2, 3):
            absorbance = 0.08 + 0.90 * viability + rng.normal(0, 0.025)
            rows.append((compound, dose, replicate, round(absorbance, 3)))
    for replicate in (1, 2, 3):                     # medium only, no cells
        rows.append((compound, "blank", replicate, round(0.08 + rng.normal(0, 0.004), 3)))
pd.DataFrame(rows, columns=["compound", "dose_uM", "replicate", "absorbance"]).to_csv(
    "data/example_mtt.csv", index=False)
