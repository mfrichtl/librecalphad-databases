from librecalphad_databases.db_utils import load_database, upsert_db_param_from_models
import numpy as np
from pycalphad import Database, Model, calculate, variables as v
import pytest
import symengine as se
from tinydb import where


def test_installed_gas_has_ideal_mixing_and_an_unaffected_carbon_endpoint():
    dbf = load_database("LC-steels-thermo.xml")
    gas_query = where("phase_name") == "GAS"
    assert not dbf.search(gas_query & (where("parameter_type") == "GD"))
    [record] = dbf.search(gas_query & (where("constituent_array") == ((v.Species("FE"),),)))
    assert record["parameter_type"] == "G" and record["parameter_order"] == 0
    assert record["parameter"].free_symbols == {se.Symbol("GGASFE")}
    assert v.P not in dbf.symbols["GGASFE"].free_symbols

    high = 6000.

    def gibbs(components, points):
        return calculate(dbf, components, "GAS", T=high, P=101325.,
                         points=points, output="GM").GM.item()

    # The same two neutral references should give ideal mixing, including
    # the C endpoint that used to pick up a spurious Fe two-state term.
    r = float(v.R)
    carbon = gibbs(["C"], [[1.]])
    iron = gibbs(["FE"], [[1.]])
    model = Model(dbf, ["C", "FE"], "GAS")
    carbon_index = [y.species.name for y in model.site_fractions].index("C")
    carbon_end = [0., 0.]
    carbon_end[carbon_index] = 1.
    mixed_end = gibbs(["C", "FE"], [carbon_end])
    mixed_half = gibbs(["C", "FE"], [[.5, .5]])
    assert mixed_end == pytest.approx(carbon, abs=1e-6, rel=0.)
    assert mixed_half == pytest.approx(.5*(carbon + iron) - r*high*np.log(2), abs=1e-6, rel=0.)


def test_installed_carbon_liquid_uses_he_selleby_reference():
    dbf = load_database("LC-steels-thermo.xml")
    phase = dbf.phases["LIQUID"]
    assert phase.sublattices == (1.,)
    assert {v.Species("C"), v.Species("FE")} <= phase.constituents[0]
    records = dbf.search(
        (where("phase_name") == phase.name) & (where("constituent_array") == ((v.Species("C"),),))
    )
    assert {record["parameter_type"] for record in records} == {"G", "GD", "THETA"}
    assert len(records) == 3 and all(record["parameter_order"] == 0 for record in records)

    carbon = v.SiteFraction(phase.name, 0, "C")
    model = Model(dbf, ["C"], phase.name)
    r = float(v.R)
    for t in (1., 298.15, 1809., 4774., 6000., 9999.999):
        # Table 4, differentiating the single Einstein mode and the
        # temperature-dependent gap independently of the native implementation.
        x = 608 / t
        q = np.exp(-x)
        d = -np.expm1(-x)
        thermal_g = 3*r*t*np.log1p(-q)
        thermal_h = 3*r*608*q/d
        z = -(34523 - 24.6*t + 1.93765*t*np.log(t))/(r*t)
        f = np.exp(-np.logaddexp(0., -z))
        gap_h = 34523 - 1.93765*t
        two_g = -r*t*np.logaddexp(0., z)
        two_h = f*gap_h
        constant = 88884 + 1.5*r*608
        quadratic = 0.0004185*t*t
        expected = (
            constant + thermal_g - quadratic + two_g,
            constant + thermal_h + quadratic + two_h,
            (thermal_h - thermal_g + two_h - two_g)/t + 0.000837*t,
            3*r*x*x*q/d**2 + 0.000837*t - 1.93765*f + f*(1-f)*gap_h**2/(r*t*t),
        )
        state = {carbon: 1., v.T: t, v.P: 101325.}
        actual = [float(expr.subs(state)) for expr in (model.GM, model.HM, model.SM, model.CPM)]
        np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-8)


def test_upsert_debye_model_rejected_before_database_changes():
    dbf = Database()
    models = {
        "xiong": {"beta": [2, "fix"], "p": [0.37, "fix"], "Tc": [1000, "fix"]},
        "debye": {"theta": [300, "fix"]},
    }

    with pytest.raises(NotImplementedError, match="Debye database export"):
        upsert_db_param_from_models(dbf, models, "BCC_A2", (("FE",), ("VA",)))

    assert dbf._parameters.all() == []
