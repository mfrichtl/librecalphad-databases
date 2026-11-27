import numpy as np
from pycalphad import Model, variables as v

from librecalphad_databases.db_utils import load_database, upsert_db_param_from_models
from libreCalphad.models import energy as en, heat_capacity as hc


def test_melt_reference_keeps_pycalphad_einstein_and_magnetic_heat_capacity():
    models = {
        "einstein": {"theta": [300]},
        "xiong": {"beta": [2], "p": [0.37], "Tc": [1000]},
        "melt": {
            "T_melt": [1811],
            "a": [46 - 3 * hc.R],
            "b": [1e20],
            "c": [0],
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
    for temperature in (1900, 3000, 9000):
        conditions = {
            v.T: temperature,
            v.SiteFraction("BCC_A2", 0, "FE"): 1,
            v.SiteFraction("BCC_A2", 1, "VA"): 1,
        }
        actual = float(builtin_capacity.subs(conditions)) + float(
            custom_capacity.subs({v.T: temperature})
        )
        tau = temperature / 1000
        denominator = 0.33471979 + 0.49649686 * (1 / 0.37 - 1)
        magnetic_capacity = (
            2
            * float(v.R)
            * np.log(3)
            / denominator
            * (tau**-7 + tau**-21 / 3 + tau**-35 / 5 + tau**-49 / 7)
        )
        expected = (
            hc._einstein_Cp(np.array([temperature]), theta=300)[0]
            + magnetic_capacity
            + hc._melt_Cp(temperature, T_melt=1811, a=46 - 3 * hc.R, b=1e20)
        )
        assert np.isclose(actual, expected, atol=0.001)
