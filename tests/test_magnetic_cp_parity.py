"""Compare the corrected Xiong fitting convention to native pycalphad."""

import numpy as np
import pandas as pd
from pycalphad import Database, calculate, variables as v
import pytest

from libreCalphad.fitting import fit_heat_capacity_candidate
from libreCalphad.models import energy as en
from libreCalphad.models import heat_capacity as hc


CASES = [pytest.param("Tc", 1024., 0.37, 2.22, [1., 3.], id="bcc-TC"),
         pytest.param("Tn", 64., 0.25, 0.7, [1., 1.], id="fcc-NT")]


def _magnetic_phase(key, critical, p, beta, site_ratios):
    db = Database("ELEMENT FE BCC_A2 55.845 0 0 !\nELEMENT VA VACUUM 0 0 0 !")
    db.add_phase("MAG", {"ihj_magnetic_structure_factor": p,
                         "ihj_magnetic_afm_factor": 0.}, site_ratios)
    db.add_phase_constituents("MAG", [["FE"], ["VA"]])
    for kind, value in (("G", 0.), ("BMAGN", beta), ({"Tc": "TC", "Tn": "NT"}[key], critical)):
        db.add_parameter(kind, "MAG", [["FE"], ["VA"]], 0, value)
    return db


def _native(db, output, temperatures):
    return calculate(db, ["FE", "VA"], "MAG", T=temperatures, P=101325.,
                     points=[[1., 1.]], output=output)[output].values.ravel()


@pytest.fixture(scope="module")
def corrected_native_xiong():
    # Forks/backports may retain old version strings. Skip only a known
    # legacy native equation, not arbitrary mismatches with the fitter.
    critical, p, beta = 1024., 0.37, 2.22
    db = _magnetic_phase("Tc", critical, p, beta, [1., 3.])
    tau = 0.98
    measured = _native(db, "CPM", [tau * critical])[0]
    a = float(v.R) * np.log1p(beta)
    b = 0.63570895 * (1 / p - 1)
    d = 0.33471979 + 0.49649686 * (1 / p - 1)
    first_three = b * (2 * tau**3 + 2 / 3 * tau**9 + 2 / 5 * tau**15)
    last = 2 / 7 * tau**21
    if np.isclose(measured, a / d * (first_three + last), rtol=1e-12, atol=1e-12):
        pytest.skip("Native Xiong parity requires pycalphad with #752")
    assert measured == pytest.approx(a / d * (first_three + b * last), rel=1e-12, abs=1e-12)


@pytest.mark.parametrize("key,critical,p,positive_beta,site_ratios", CASES)
@pytest.mark.parametrize("moment", ["positive", "zero", "negative", "below-minus-one"])
def test_xiong_thermodynamics_match_corrected_native(
    corrected_native_xiong, key, critical, p, positive_beta, site_ratios, moment,
):
    beta = {"positive": positive_beta, "zero": 0., "negative": -0.5, "below-minus-one": -2.}[moment]
    db = _magnetic_phase(key, critical, p, beta, site_ratios)
    probe = critical * np.array([0.001, 0.03, 0.3, 0.8, 0.999999, 1., 1.000001, 1.5, 5., 100.])
    amplitude = float(v.R) * np.log1p(max(beta, 0))
    denominator = 0.33471979 + 0.49649686 * (1 / p - 1)
    # Subtract the positive-side native G(0+) and T*G'(0+) to get the
    # fitter's ground-state reference. Do not sample native at 0 K.
    h_shift = amplitude * 0.38438376 * critical / (p * denominator)
    for output, fitted, shift in (
        ("GM", en._xiong_gibbs(probe, beta, p, critical), h_shift - probe * amplitude),
        ("HM", en._xiong_enthalpy(probe, beta, p, critical), h_shift),
        ("SM", en._xiong_entropy(probe, beta, p, critical), amplitude),
        ("CPM", hc._xiong_Cp(probe, beta=beta, p=p, **{key: critical}), 0.),
    ):
        np.testing.assert_allclose(fitted, _native(db, output, probe) + shift,
                                   rtol=1e-12, atol=1e-10, err_msg=output)


@pytest.mark.parametrize("key,critical,p,beta,site_ratios", CASES)
def test_all_fixed_candidate_uses_corrected_native_cp(
    corrected_native_xiong, key, critical, p, beta, site_ratios,
):
    temperatures = critical * np.array([0.1, 0.5, 0.999999, 1., 1.000001, 1.5, 3.])
    expected = _native(_magnetic_phase(key, critical, p, beta, site_ratios), "CPM", temperatures)
    coefficients = {"beta": beta, "p": p, key: critical}
    candidate = fit_heat_capacity_candidate(
        pd.DataFrame({"temperature": temperatures, "Cp": expected}),
        {"xiong": {name: [value, "fix"] for name, value in coefficients.items()}},
        normalization_basis="synthetic one-atom unary molar basis",
    )
    assert candidate.outcome == "not_optimized"
    assert candidate.provenance["xiong_convention"] == "xiong-2012-eq13"
    np.testing.assert_allclose(candidate.predictions, expected, rtol=1e-12, atol=1e-12)
    objective = np.linalg.norm((np.asarray(candidate.predictions) - expected) / expected)
    assert candidate.objective_value == pytest.approx(objective, rel=1e-12, abs=1e-15)
    assert candidate.coefficients["xiong"] == coefficients
