from math import exp, inf, log, nextafter
from pathlib import Path
import runpy

import numpy as np
from pycalphad import Database, Model, variables as v
import pytest
from symengine import Lambdify


SCRIPT = (
    Path(__file__).parents[1] / "librecalphad_databases" / "LC-steels_validation"
    / "FE" / "FE-review-vacancies.py"
)


@pytest.fixture(scope="module")
def review():
    return runpy.run_path(str(SCRIPT))


def test_relaxed_properties_follow_derivatives_and_dilute_limit(review):
    tc, h_pm, h_fm, entropy = 1042.28732444, 173000.0, 193000.0, 1.5
    expression = review["vacancy_interaction"](tc, h_pm, h_fm, entropy)
    interaction = Lambdify([v.T], [expression, expression.diff(v.T), expression.diff(v.T, 2)])
    correction = review["correction"]
    empty, gas_constant = review["EMPTY"], float(v.R)
    for t in (900.0, tc, 1750.0):
        x, (g, h, s, cp) = correction(t, interaction)
        step = 0.05
        x_lo, (g_lo, h_lo, _, _) = correction(t - step, interaction)
        x_hi, (g_hi, h_hi, _, _) = correction(t + step, interaction)
        assert x_lo < x < x_hi
        assert s == pytest.approx(-(g_hi - g_lo) / (2 * step), rel=2e-6)
        assert cp == pytest.approx((h_hi - h_lo) / (2 * step), rel=2e-6)
        assert h == pytest.approx(g + t * s)
        rt = gas_constant * t
        gf = h_pm - entropy * rt + (h_fm - h_pm) * max(1 - t / tc, 0)**3
        assert empty + (gf - empty) * (1 - x)**2 + rt * log(x) == pytest.approx(0, abs=1e-7)
        assert x == pytest.approx(exp(-gf / rt), rel=5e-4)


def test_native_xml_preserves_occupied_reference_and_normalizes_by_fe_atoms(review, tmp_path):
    db = Database()
    phase = "BCC_A2"
    db.elements.update(["FE", "VA"])
    db.species.update([v.Species("FE"), v.Species("VA")])
    db.add_phase(phase, {"ihj_magnetic_afm_factor": 0.0, "ihj_magnetic_structure_factor": 0.37}, [1, 3])
    db.add_phase_constituents(phase, [["FE"], ["VA"]])
    h_pm, h_fm, entropy, tc = 173000.0, 193000.0, 1.5, 1042.28732444
    for kind, value in (("G", 500 + 2 * v.T), ("BMAGN", 2.6), ("TC", tc), ("THETA", 5.7)):
        db.add_parameter(kind, phase, [["FE"], ["VA"]], 0, value)
    occupied = Model(db, ["FE", "VA"], phase)
    trial, _, _ = review["build_trial"](db, occupied, h_pm, h_fm, entropy)
    output = tmp_path / "trial.xml"
    trial.to_file(str(output), fmt="xml")
    loaded = Database(str(output))
    assert db.phases[phase].constituents[0] == {v.Species("FE")}
    assert loaded.phases[phase].constituents[0] == {v.Species("FE"), v.Species("VA")}
    baseline = review["model_thermo"](db, phase)
    native = review["model_thermo"](loaded, phase)
    empty, gas_constant = review["EMPTY"], float(v.R)
    for t in (600, nextafter(tc, -inf), tc, nextafter(tc, inf), 1750):
        reference = baseline(t)
        np.testing.assert_allclose(native([t, 1, 0]), reference, atol=1e-8, rtol=0)
        gf = h_pm - entropy * gas_constant * t + (h_fm - h_pm) * max(1 - t / tc, 0)**3
        for x in (1e-5, 0.5, 0.9999):
            site_g = ((1 - x) * reference[0] + x * empty + x * (1 - x) * (gf - empty)
                      + gas_constant * t * ((1 - x) * log(1 - x) + x * log(x)))
            assert native([t, 1 - x, x])[0] == pytest.approx(site_g / (1 - x), rel=5e-13)
