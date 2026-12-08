import numpy as np
import pandas as pd
import pytest

from analyse_mtt import fit_ic50, hill, percent_viability, validate


def test_fit_recovers_known_ic50():
    dose = np.array([5, 10, 20, 40, 80, 160.0])
    ic50, slope = fit_ic50(dose, hill(dose, 35, 1.4))
    assert ic50 == pytest.approx(35, rel=0.01)
    assert slope == pytest.approx(1.4, rel=0.01)


def test_blank_correction():
    df = pd.DataFrame({"compound": ["x"] * 3, "dose_uM": ["blank", "0", "10"],
                       "replicate": [1, 1, 1], "absorbance": [0.1, 1.1, 0.6]})
    assert percent_viability(df)["viability"].tolist() == pytest.approx([100, 50])


def test_missing_blank_is_rejected():
    df = pd.DataFrame({"compound": ["x"], "dose_uM": [0], "replicate": [1], "absorbance": [1.0]})
    with pytest.raises(ValueError, match="no blank"):
        validate(df)
