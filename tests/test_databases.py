from librecalphad_databases.db_utils import load_database, upsert_db_param_from_models
import importlib.resources as impresources
import numpy as np
from pycalphad import Database, Model, calculate, variables as v
import pytest
import symengine as se
from tinydb import where


def test_load_lc_steels_thermo_xml():
    dbf = load_database("LC-steels-thermo.xml")
    assert {"BCC_A2", "FCC_A1", "LIQUID"} <= set(dbf.phases)


def test_installed_monatomic_carbon_gas_reference():
    dbf = load_database("LC-steels-thermo.xml")
    gas = dbf.phases["GAS"]
    carbon = ((v.Species("C"),),)
    assert gas.sublattices == (1.,)
    assert gas.constituents == (frozenset({v.Species("C"), v.Species("FE")}),)
    assert gas.model_hints == {}
    [record] = dbf.search((where("phase_name") == "GAS") & (where("constituent_array") == carbon))
    assert record["parameter_type"] == "G" and record["parameter_order"] == 0
    assert record["parameter"].free_symbols == {se.Symbol("GGASC")}
    assert v.P not in dbf.symbols["GGASC"].free_symbols

    def property_at_room_temperature(phase, output):
        return calculate(dbf, ["C"], phase, T=298.15, P=101325., points=[[1.]],
                         output=output)[output].item()

    formation_h = property_at_room_temperature("GAS", "HM") - property_at_room_temperature("GRAPHITE_A9", "HM")
    assert formation_h == pytest.approx(716855., abs=1e-8, rel=0.)
    assert property_at_room_temperature("GAS", "SM") == pytest.approx(158.100, abs=1e-9, rel=0.)
    assert property_at_room_temperature("GAS", "CPM") == pytest.approx(20.83865979, abs=1e-8, rel=0.)


def test_installed_neutral_iron_gas_reference():
    dbf = load_database("LC-steels-thermo.xml")
    gas_query = where("phase_name") == "GAS"
    assert not dbf.search(gas_query & (where("parameter_type") == "GD"))
    [record] = dbf.search(gas_query & (where("constituent_array") == ((v.Species("FE"),),)))
    assert record["parameter_type"] == "G" and record["parameter_order"] == 0
    assert record["parameter"].free_symbols == {se.Symbol("GGASFE")}
    assert v.P not in dbf.symbols["GGASFE"].free_symbols

    boil, high = 3133.345, 6000.

    def property_at(components, phase, temperatures, points, output):
        return calculate(dbf, components, phase, T=temperatures, P=101325., points=points,
                         output=output)[output].values.ravel()

    for output, expected in (("GM", 0.), ("HM", 349585.)):
        gas = property_at(["FE"], "GAS", [boil], [[1.]], output)
        liquid = property_at(["FE"], "LIQUID", [boil], [[1.]], output)
        np.testing.assert_allclose(gas - liquid, [expected], atol=1e-6, rtol=0)
    [cp] = property_at(["FE"], "GAS", [high], [[1.]], "CPM")
    assert cp == pytest.approx(38.21695346580427, abs=1e-8, rel=0.)

    # The same two neutral references should give ideal mixing, including
    # the C endpoint that used to pick up a spurious Fe two-state term.
    r = float(v.R)
    carbon = property_at(["C"], "GAS", [high], [[1.]], "GM").item()
    iron = property_at(["FE"], "GAS", [high], [[1.]], "GM").item()
    model = Model(dbf, ["C", "FE"], "GAS")
    carbon_index = [y.species.name for y in model.site_fractions].index("C")
    carbon_end = [0., 0.]
    carbon_end[carbon_index] = 1.
    [mixed_end] = property_at(["C", "FE"], "GAS", [high], [carbon_end], "GM")
    [mixed_half] = property_at(["C", "FE"], "GAS", [high], [[.5, .5]], "GM")
    assert mixed_end == pytest.approx(carbon, abs=1e-6, rel=0.)
    assert mixed_half == pytest.approx(.5*(carbon + iron) - r*high*np.log(2), abs=1e-6, rel=0.)


def test_installed_graphite_has_calibrated_reference_without_native_theta():
    dbf = load_database("LC-steels-thermo.xml")
    phase = dbf.phases["GRAPHITE_A9"]
    assert tuple(phase.sublattices) == (1.,)
    assert phase.constituents == (frozenset({v.Species("C")}),)
    [record] = dbf.search(where("phase_name") == phase.name)
    assert record["parameter_type"] == "G"
    assert record["parameter_order"] == 0
    assert record["constituent_array"] == ((v.Species("C"),),)
    ser = dbf.refstates["C"]
    assert ser["phase"] == phase.name
    assert ser["mass"] == 12.011
    # Retained reference metadata, not the thermal values of the crossover fit.
    assert ser["H298"] == pytest.approx(1052.6633126530219)
    assert ser["S298"] == pytest.approx(5.721232611440682)

    graphite = Model(dbf, ["C"], phase.name)
    assert v.P not in graphite.GM.free_symbols
    carbon = v.SiteFraction(phase.name, 0, "C")
    room = {v.T: 298.15, v.P: 101325., carbon: 1.}
    near_zero = {**room, v.T: 1e-3}
    h_room = float(graphite.HM.subs(room))
    assert h_room == pytest.approx(0., abs=1e-8)
    assert float(graphite.SM.subs(room)) == pytest.approx(5.721944206573336, abs=1e-10)
    assert float(graphite.SM.subs(near_zero)) == pytest.approx(0., abs=1e-6)
    assert h_room - float(graphite.HM.subs(near_zero)) == pytest.approx(1051.9904805591832, abs=1e-8)
    assert float(graphite.heat_capacity.subs({**room, v.T: 6000.})) == pytest.approx(
        29.853364970364883, abs=1e-10
    )


def test_installed_diamond_uses_wagman_formation_enthalpy():
    dbf = load_database("LC-steels-thermo.xml")
    phase = dbf.phases["DIAMOND_A4"]
    assert tuple(phase.sublattices) == (1.,)
    assert phase.constituents == (frozenset({v.Species("C")}),)
    assert phase.model_hints == {}
    [record] = dbf.search(where("phase_name") == phase.name)
    assert record["parameter_type"] == "G"
    assert record["parameter_order"] == 0
    assert record["constituent_array"] == ((v.Species("C"),),)
    assert record["parameter"].free_symbols == {se.Symbol("GDIAC")}
    assert dbf.refstates["C"]["phase"] == "GRAPHITE_A9"

    def room_properties(phase_name):
        model = Model(dbf, ["C"], phase_name)
        assert v.P not in model.GM.free_symbols
        state = {v.T: 298.15, v.SiteFraction(phase_name, 0, "C"): 1.}
        return np.array([float(expr.subs(state)) for expr in (
            model.GM, model.HM, model.SM, model.heat_capacity,
        )])

    diamond = room_properties(phase.name)
    graphite = room_properties("GRAPHITE_A9")
    np.testing.assert_allclose((diamond-graphite)[:2], [2903.448363548712, 1896.6072],
                               rtol=0, atol=1e-8)
    assert diamond[3] == pytest.approx(6.1452554172539, abs=1e-10)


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
    graphite = Model(dbf, ["C"], "GRAPHITE_A9")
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

    graphite_carbon = v.SiteFraction("GRAPHITE_A9", 0, "C")
    delta_g = model.GM.subs({carbon: 1.}) - graphite.GM.subs({graphite_carbon: 1.})
    for t, sign in ((4795.04, 1), (4795.06, -1)):
        assert sign*float(delta_g.subs({v.T: t, v.P: 101325.})) > 0


def test_upsert_db_param_from_einstein_model():
    db_file = impresources.files("tests.test_database_files") / "test.tdb"
    dbf = Database(db_file)
    model_dict = {"einstein": {"theta": [300, "fix"]}}
    species_dict = {sp.name: sp for sp in dbf.species}
    constituent_array = ((species_dict["FE"],), (species_dict["VA"],))
    query = (
        (where("phase_name") == "BCC_A2")
        & (where("parameter_type") == "THETA")
        & (where("constituent_array") == constituent_array)
    )
    dbf = upsert_db_param_from_models(dbf, model_dict, "BCC_A2", constituent_array)
    search = dbf.search(query)
    assert len(search) == 1
    assert np.isclose(300, np.exp(float(search[0]["parameter"].args[0])))


def test_upsert_debye_model_rejected_before_database_changes():
    dbf = Database()
    models = {
        "xiong": {"beta": [2, "fix"], "p": [0.37, "fix"], "Tc": [1000, "fix"]},
        "debye": {"theta": [300, "fix"]},
    }

    with pytest.raises(NotImplementedError, match="Debye database export"):
        upsert_db_param_from_models(dbf, models, "BCC_A2", (("FE",), ("VA",)))

    assert dbf._parameters.all() == []


def test_upsert_db_param_from_xiong_model():
    db_file = impresources.files("tests.test_database_files") / "test.tdb"
    dbf = Database(db_file)
    model_dict = {
        "xiong": {"beta": [5, "fix"], "p": [0.27, "fix"], "Tc": [1000, "fix"]}
    }
    species_dict = {sp.name: sp for sp in dbf.species}
    constituent_array = ((species_dict["FE"],), (species_dict["VA"],))
    dbf = upsert_db_param_from_models(dbf, model_dict, "BCC_A2", constituent_array)
    query = (
        (where("phase_name") == "BCC_A2")
        & (where("parameter_type") == "BMAGN")
        & (where("constituent_array") == constituent_array)
    )
    search = dbf.search(query)
    assert np.isclose(5, float(search[0]["parameter"].args[0]))

    query = (
        (where("phase_name") == "BCC_A2")
        & (where("parameter_type") == "TC")
        & (where("constituent_array") == constituent_array)
    )
    search = dbf.search(query)
    assert len(search) == 1
    assert np.isclose(1000, float(search[0]["parameter"].args[0]))


def test_upsert_db_param_from_twostate_model():
    db_file = impresources.files("tests.test_database_files") / "test.tdb"
    dbf = Database(db_file)
    model_dict = {
        "two-state": {
            "expression": "a + b*T",
            "a": [10000, "fix"],
            "b": [5, "fix"],
            "symbols": ["a", "b"],
        }
    }
    species_dict = {sp.name: sp for sp in dbf.species}
    constituent_array = ((species_dict["FE"],), (species_dict["VA"],))
    dbf = upsert_db_param_from_models(dbf, model_dict, "BCC_A2", constituent_array)
    query = (
        (where("phase_name") == "BCC_A2")
        & (where("parameter_type") == "GD")
        & (where("constituent_array") == constituent_array)
    )
    search = dbf.search(query)
    T = se.symbols("T")
    assert search[0]["parameter"].args[0] == 10000 + 5 * T
