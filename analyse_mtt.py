"""MTT assay analysis: input checks, plate QC, % viability, IC50 with 95 % confidence interval.

Usage: python analyse_mtt.py data/example_mtt.csv
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


REQUIRED = ["compound", "dose_uM", "replicate", "absorbance"]


def validate(df):
    """Stop early with a clear message if the input file cannot be analysed."""
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {', '.join(missing)}")
    if df[REQUIRED].isna().any().any():
        raise ValueError("The file has empty cells")
    for compound, group in df.groupby("compound"):
        doses = group["dose_uM"].astype(str)
        if "blank" not in set(doses):
            raise ValueError(f"{compound}: no blank wells")
        numeric = pd.to_numeric(doses[doses != "blank"])
        if not (numeric == 0).any():
            raise ValueError(f"{compound}: no untreated control (dose 0)")
        if numeric[numeric > 0].nunique() < 4:
            raise ValueError(f"{compound}: at least 4 treated doses are needed")


def quality_control(data, max_cv=15.0):
    """Coefficient of variation of blank-corrected replicate wells at each dose."""
    qc = data.groupby(["compound", "dose_uM"])["viability"].agg(["mean", "std", "count"])
    qc["cv_percent"] = qc["std"] / qc["mean"].abs() * 100
    qc["flag"] = np.where(qc["cv_percent"] > max_cv, "check replicates", "ok")
    return qc.reset_index().round(2)


def percent_viability(df):
    """Subtract the blank, then express each well relative to the untreated control."""
    results = []
    for compound, group in df.groupby("compound"):
        is_blank = group["dose_uM"].astype(str) == "blank"
        blank = group.loc[is_blank, "absorbance"].mean()
        wells = group.loc[~is_blank].copy()
        wells["dose_uM"] = wells["dose_uM"].astype(float)
        control = wells.loc[wells["dose_uM"] == 0, "absorbance"].mean() - blank
        wells["viability"] = (wells["absorbance"] - blank) / control * 100
        results.append(wells)
    return pd.concat(results)


def hill(dose, ic50, slope):
    """Two-parameter logistic curve running from 100 % down to 0 % viability."""
    return 100 / (1 + (dose / ic50) ** slope)


def fit_ic50(dose, viability):
    """Least-squares fit of the Hill curve. Returns (IC50, slope)."""
    params, _ = curve_fit(hill, dose, viability, p0=[np.median(dose), 1],
                          bounds=([1e-6, 0.1], [1e6, 10]))
    return params


def bootstrap_ci(treated, n=1000, seed=1):
    """95 % interval for IC50, resampling replicate wells within each dose."""
    rng = np.random.default_rng(seed)
    groups = [(d, g["viability"].to_numpy()) for d, g in treated.groupby("dose_uM")]
    dose = np.concatenate([np.full(len(v), d) for d, v in groups])
    estimates = [fit_ic50(dose, np.concatenate([rng.choice(v, len(v)) for _, v in groups]))[0]
                 for _ in range(n)]
    return np.percentile(estimates, [2.5, 97.5])


def r_squared(observed, predicted):
    residual = np.sum((observed - predicted) ** 2)
    return 1 - residual / np.sum((observed - observed.mean()) ** 2)


def main(path):
    raw = pd.read_csv(path)
    validate(raw)
    data = percent_viability(raw)
    Path("results").mkdir(exist_ok=True)
    quality_control(data).to_csv("results/quality_control.csv", index=False)
    fig, ax = plt.subplots(figsize=(7, 5))
    table = []

    for compound, group in data.groupby("compound"):
        stats = group.groupby("dose_uM")["viability"].agg(["mean", "std"])
        treated = group[group["dose_uM"] > 0]
        top_dose = treated["dose_uM"].max()
        ic50, slope = fit_ic50(treated["dose_uM"], treated["viability"])
        fit_quality = r_squared(treated["viability"], hill(treated["dose_uM"], ic50, slope))
        # Do not report an IC50 that lies outside the tested range
        if stats["mean"].iloc[1:].min() > 50 or ic50 > top_dose:
            reported, interval = f"> {top_dose:g}", "not estimated"
        else:
            low, high = bootstrap_ci(treated)
            reported, interval = f"{ic50:.1f}", f"{low:.1f} to {high:.1f}"
        table.append({"compound": compound, "IC50_uM": reported, "CI95_uM": interval,
                      "hill_slope": round(slope, 2), "R2": round(fit_quality, 3)})

        points = stats[stats.index > 0]
        line = ax.errorbar(points.index, points["mean"], yerr=points["std"],
                           fmt="o", capsize=4, label=f"{compound} (IC50 {reported} uM)")
        x = np.logspace(np.log10(points.index.min()), np.log10(top_dose), 200)
        ax.plot(x, hill(x, ic50, slope), color=line[0].get_color())

    ax.axhline(50, color="grey", linestyle="--", linewidth=1)
    ax.set_xscale("log")
    ax.set_xlabel("Concentration (uM)")
    ax.set_ylabel("Cell viability (% of untreated control)")
    ax.set_title("MTT dose-response (mean ± SD of replicate wells)")
    ax.legend()
    fig.tight_layout()
    fig.savefig("results/dose_response.png", dpi=200)
    pd.DataFrame(table).to_csv("results/ic50.csv", index=False)
    print(pd.DataFrame(table).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data/example_mtt.csv")
