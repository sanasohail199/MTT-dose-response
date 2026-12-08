# MTT dose-response analysis

Turns raw MTT absorbance readings into % cell viability, fitted dose-response curves and IC50 values.

- Checks the input file and stops with a clear message if controls are missing
- Flags doses where replicate wells disagree (CV above 15 %)
- Reports IC50 with a bootstrap 95 % confidence interval and R²
- Includes automated tests

**The data in `data/example_mtt.csv` is simulated for demonstration. It is not experimental data.**

![Dose-response curves](results/dose_response.png)

## Run it
    pip install -r requirements.txt
    python analyse_mtt.py data/example_mtt.csv

## Input format
CSV with columns `compound, dose_uM, replicate, absorbance`. Use `0` for the untreated control and
`blank` for medium-only wells.

## Method
1. Subtract the mean blank from each well.
2. Express each well as a percentage of the untreated control.
3. Fit `100 / (1 + (dose / IC50) ** slope)` with SciPy.
4. If the IC50 falls outside the tested doses, report it as "greater than the top dose".

## Outputs
`results/ic50.csv`, `results/quality_control.csv`, `results/dose_response.png`

## Tests
    pytest

## Limitations
The confidence interval reflects only well-to-well noise in this plate.
Assumes viability runs from 100 % to 0 %. Replicate wells are technical replicates; conclusions need
independent biological repeats.
