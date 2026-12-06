"""Check the fixed-composition stationarity against the formula-energy minimum."""

import importlib.util
from pathlib import Path

import numpy as np
from pycalphad import variables as v
import pytest
from scipy.optimize import minimize_scalar
from scipy.special import xlogy


DRIVER = (Path(__file__).resolve().parents[1] / "librecalphad_databases"
          / "LC-steels_validation" / "C-FE" / "check_fe_vacancies.py")
SPEC = importlib.util.spec_from_file_location("check_fe_vacancies", DRIVER)
CLOSURE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CLOSURE)


@pytest.mark.parametrize("x, m, interstitial", [(0., 3, 0.), (.002, 3, 0.), (.28, 1, -36300.)])
@pytest.mark.parametrize("coupling", [-50000., 0., 50000.])
def test_relaxation_agrees_with_formula_energy_minimum(x, m, interstitial, coupling):
    t, empty, interaction = 1750., 250000., -110000.

    def mixing(z):
        return xlogy(z, z) + xlogy(1-z, 1-z)

    def gibbs(u):
        y = (1-u)*x/(m*(1-x))
        energy = (u*empty + u*(1-u)*interaction + interstitial*y*(1-y)
                  + float(v.R)*t*(mixing(u) + m*mixing(y)) + m*y*u*coupling)
        return energy / (1-u + m*y)

    result = minimize_scalar(gibbs, bounds=(0, .01), method="bounded", options={"xatol": 1e-14})
    assert result.success
    u, delta = CLOSURE.vacancy_correction(t, x, m, empty, interaction, interstitial, coupling)
    np.testing.assert_allclose(u, result.x, atol=1e-8, rtol=0)
    np.testing.assert_allclose(delta, result.fun - gibbs(0), atol=1e-8, rtol=0)


def test_minimum_check_rejects_unverified_curvature_regime():
    with pytest.raises(ValueError, match="unique-minimum check"):
        CLOSURE.vacancy_correction(1750., .28, 1, 250000., -110000., -36300., 500000.)
