import numpy as np
from pycalphad import Model, variables as v

from librecalphad_databases.db_utils import load_database, upsert_db_param_from_models
from libreCalphad.models import energy as en, heat_capacity as hc


def test_melt_reference_keeps_pycalphad_einstein_and_magnetic_heat_capacity():
    models = {
        "einstein": {"theta": [300, "fix"]},
        "xiong": {"beta": [2, "fix"], "p": [0.37, "fix"], "Tc": [1000, "fix"]},
        "symbolic": {"expression": "0.005*T", "temp_bounds": [0, 1811]},
        "melt": {
            "T_melt": [1811, "fix"],
            "T_high": [4000, "fix"],
            "liquid_Cp": [46, "fix"],
        },
    }
    database = load_database("LC-steels-input.xml")
    species = {item.name: item for item in database.species}
    upsert_db_param_from_models(
        database, models, "BCC_A2", ((species["FE"],), (species["VA"],))
    )
    phase = Model(database, ["FE", "VA"], "BCC_A2")
    builtins = phase.einstein_energy(database) + phase.magnetic_energy(database)
    builtin_capacity = -v.T * builtins.diff(v.T, 2)
    custom = en.create_espei_custom_refstate_stable(models)
    custom_capacity = -v.T * custom.diff(v.T, 2)
    temperatures = np.array([1810.999, 1811., 1811.001, 3000., 4000., 9000.])
    fitted = hc.evaluate_fixed_heat_capacity(temperatures, models)
    for temperature, expected in zip(temperatures, fitted, strict=True):
        conditions = {
            v.T: temperature,
            v.SiteFraction("BCC_A2", 0, "FE"): 1,
            v.SiteFraction("BCC_A2", 1, "VA"): 1,
        }
        actual = float(builtin_capacity.subs(conditions)) + float(
            custom_capacity.subs({v.T: temperature})
        )
        assert np.isclose(actual, expected, rtol=1e-10)
    assert np.isclose(fitted[-2], 46., rtol=1e-12)
