from pathlib import Path
import runpy

import numpy as np
from pycalphad import Database, Model, calculate, variables as v
import pytest


SCRIPT = (
    Path(__file__).parents[1] / "librecalphad_databases" / "LC-steels_validation"
    / "C-FE" / "review_bcc_curvature.py"
)


@pytest.fixture(scope="module")
def add_curvature():
    return runpy.run_path(str(SCRIPT))["add_curvature"]


@pytest.mark.parametrize("l0", [-100_000., 0., 100_000.])
def test_matched_bcc_curvature_preserves_the_dilute_insertion_limit(add_curvature, l0):
    db = Database("""
        ELEMENT FE BCC_A2 55.845 0 0 !
        ELEMENT C GRAPHITE 12.011 0 0 !
        ELEMENT VA VACUUM 0 0 0 !
        TYPE_DEFINITION % SEQ * !
        PHASE BCC_A2 % 2 1 3 !
        CONSTITUENT BCC_A2 :FE:C,VA: !
        PARAMETER G(BCC_A2,FE:VA;0) 1 -30000; 3000 N !
        PARAMETER G(BCC_A2,FE:C;0) 1 20000; 3000 N !
    """)
    phase = "BCC_A2"
    components = ["C", "FE", "VA"]
    x = np.array([0., 1.e-5, .001, .02, .24])
    occupancy = x / (3 * (1-x))
    fractions = {v.Y(phase, 0, "FE"): np.ones_like(x),
                 v.Y(phase, 1, "C"): occupancy, v.Y(phase, 1, "VA"): 1-occupancy}
    model = Model(db, components, phase)
    points = np.column_stack([fractions[site] for site in model.site_fractions])
    before = calculate(db, components, phase, T=1750., P=101325., model=model, points=points).GM.values
    add_curvature(db, phase, l0)
    after = calculate(db, components, phase, T=1750., P=101325., points=points).GM.values
    delta = (after-before).ravel()
    np.testing.assert_allclose(delta, -l0*x**2/(9*(1-x)), atol=1e-9, rtol=0.)
    assert abs(delta[1]/x[1]) < 0.12  # J/mol per unit x_C at x_C = 10 ppm
