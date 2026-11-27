import numpy as np
from pycalphad import Database, Model, variables as v
import pytest
import symengine as se

from libreCalphad.models import energy as en, heat_capacity as hc


def polynomial_properties(temperatures):
    """Cp=7+0.03*T+2e-5*T**2 with zero added integration constants."""
    temperatures = np.asarray(temperatures)
    enthalpy = (7. * temperatures + 0.03 * temperatures**2 / 2
                + 2e-5 * temperatures**3 / 3)
    entropy = (7. * np.log(temperatures) + 0.03 * temperatures
               + 2e-5 * temperatures**2 / 2)
    return {"GM": enthalpy - temperatures * entropy, "HM": enthalpy, "SM": entropy,
            "CPM": 7. + 0.03 * temperatures + 2e-5 * temperatures**2}


@pytest.mark.parametrize("constituents,ratios,normalization", [
    ((("AL",),), (1,), 1.),
    ((("AL",), ("NI",)), (1, 1), 2.),
])
def test_isolated_unary_and_compound_model_properties_before_after_xml(
    tmp_path, constituents, ratios, normalization,
):
    # Explicit formula-unit basis; Model divides by the declared sum of site ratios.
    models = {
        "symbolic_low": {"expression": "c+slope*T+q*T**2",
                         "temp_bounds": [0., 1000.],
                         "q": [2e-5], "c": [7.], "slope": [0.03]},
        "symbolic_high": {"expression": "capacity", "temp_bounds": [1000., 2000.],
                          "capacity": [40.]},
    }
    db = Database()
    components = [array[0] for array in constituents]
    db.elements.update(components)
    db.species.update(v.Species(name) for name in components)
    db.add_phase("SYNTH", {}, ratios)
    db.add_phase_constituents("SYNTH", constituents)
    db.symbols["GSYN"] = en.create_espei_custom_refstate_stable(models)
    # A test-only reference consumer, not an alternate live export workflow.
    db.add_parameter("G", "SYNTH", constituents, 0, se.Symbol("GSYN"))
    path = tmp_path / "synthetic.xml"
    db.to_file(path)
    loaded = Database(path)
    for database in (db, loaded):
        # Raw masks survive XML. Model may extrapolate outside the outer domain;
        # do not confuse a raw fallback with a property-domain validity guarantee.
        assert float(database.symbols["GSYN"].subs({v.T: 2000.001})) == 0.
        model = Model(database, components, "SYNTH")
        for temperature in (100., 300., 999.999, 1000., 1000.001, 1999.999):
            conditions = {v.T: temperature, **{
                v.SiteFraction("SYNTH", index, array[0]): 1.
                for index, array in enumerate(constituents)
            }}
            if temperature < 1000.:
                expected = polynomial_properties(temperature)
            else:
                expected = {"GM": 40.*temperature*(1.-np.log(temperature)),
                            "HM": 40.*temperature, "SM": 40.*np.log(temperature),
                            "CPM": 40.}
            for name, value in expected.items():
                actual = float(getattr(model, name).subs(conditions))
                assert actual == pytest.approx(
                    value/normalization, rel=1e-10, abs=1e-10,
                )
    # Compare the Cp fitter's declared formula on the same interior rows/basis.
    temperatures = np.array([100., 300., 999.999])
    fitted_cp = hc._symbolic_Cp(
        temperatures, expression="c+slope*T+q*T**2",
        coefficients={"c": 7., "slope": 0.03, "q": 2e-5}, temp_bounds=(0., 1000.),
    )
    np.testing.assert_allclose(fitted_cp, polynomial_properties(temperatures)["CPM"])
