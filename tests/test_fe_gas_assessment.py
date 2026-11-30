"""The Fe GAS assessment keeps its fixed Cp and XML Gibbs paths consistent."""

import importlib.util
from pathlib import Path

import numpy as np
from pycalphad import Database, variables as v
import pytest
from scipy.constants import c, h, k
from tinydb import where

from libreCalphad.fitting import fit_heat_capacity_candidate
from libreCalphad.models.energy import create_espei_custom_refstate_stable
from librecalphad_databases.db_utils import load_database
from librecalphad_databases.endmember_implementation import verify_implementation_roundtrip


@pytest.fixture(scope="module")
def gas():
    source = (Path(__file__).resolve().parents[1] / "librecalphad_databases"
              / "LC-steels_validation/FE/FE-fit-gas.py")
    spec = importlib.util.spec_from_file_location("fe_gas_assessment", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_fixed_cp_and_reference_agree_with_independent_two_level_partition(gas):
    t = np.array([100., 298.15, 1000., 3133.345])
    r = float(v.R)
    wave = np.array([400., 0., 400.])
    block = gas.level_block(wave, [0, 4, 2], np.zeros(3), 3)
    assert block["degeneracy"] == [9, 1 + 5]
    theta = 400 * 100*h*c/k
    q = 6*np.exp(-theta/t)
    excited = q/(9+q)
    cp = r * (2.5 + (theta/t)**2 * excited*(1-excited))
    dataset = {
        "components": ["FE"], "phases": ["GAS"], "output": "CPM",
        "solver": {"mode": "manual", "sublattice_site_ratios": [1],
                   "sublattice_configurations": [["FE"]]},
        "conditions": {"P": 101325., "T": t.tolist()},
        "values": [cp[:, None].tolist()], "reference": "Synthetic two-level test",
    }
    candidate = fit_heat_capacity_candidate(
        [dataset], gas.cp_model(block, r), normalization_basis=gas.BASIS,
    )
    assert candidate.outcome == "not_optimized"
    np.testing.assert_allclose(candidate.predictions, cp, rtol=0, atol=1e-12)
    h0, s0 = 410000., 149.
    enthalpy = h0 + r*(2.5*t + theta*excited)
    s = s0 + r*(2.5*np.log(t/298.15) + np.log(9+q) + theta*excited/t)
    np.testing.assert_allclose(gas.partition_properties(t, block, r, h0, s0),
                                np.column_stack((enthalpy-t*s, enthalpy, s, cp)), rtol=1e-13)
    with pytest.raises(ValueError, match="positive temperatures"):
        gas.partition_properties([0.], block, r)


@pytest.mark.parametrize("wave,j", [
    ([0., 400., 400.], [4, 2, 2]),
    ([0., 400., 0.], [4, 2, 3]),
    ([0., 400., 401.], [3, 2, 2]),
])
def test_rejects_duplicate_level_identities_or_invalid_ground(gas, wave, j):
    with pytest.raises(ValueError, match="distinct .* levels and one J=4 ground zero"):
        gas.level_block(np.array(wave), j, np.zeros(3), 3)


def test_detached_export_removes_gas_gd_and_preserves_carbon_and_condensed(gas, tmp_path):
    source = load_database("LC-steels-thermo.xml")
    r = float(v.R)
    block = {"theta_K": [0., 600., 10000.], "degeneracy": [9, 7, 11], "T_ref_K": 298.15}
    model = {"monatomic_partition": block, "offset": {"HM": [410000.], "SM": [149.]}}
    expr = create_espei_custom_refstate_stable(model)
    original_symbol = source.symbols["GGASFE"]
    # Supply the historical native-GD layout explicitly; the live database
    # already uses the neutral partition sum.
    source.add_parameter("GD", "GAS", [["FE"]], 0, 7200.)
    installed_gaps = source.search(gas.gas_gd())
    assert installed_gaps
    # Add a wildcard GAS gap in an isolated fixture to exercise phase-wide removal.
    source.add_parameter("GD", "GAS", [["*"]], 0, 510.)
    working = gas.replace_gas_reference(source, expr)
    assert len(source.search(gas.gas_gd())) == len(installed_gaps) + 1
    assert not working.search(gas.gas_gd())
    assert source.symbols["GGASFE"] == original_symbol
    assert source.symbols["GGASC"] == working.symbols["GGASC"]
    liquid = where("phase_name") == "LIQUID"
    assert source.search(liquid) == working.search(liquid)
    path = tmp_path / "test.xml"
    working.to_file(path, fmt="xml")
    exported = Database(path)
    assert verify_implementation_roundtrip(working, exported)["status"] == "passed"
    t = np.array([150., 298.15, 3133.345, 6000.])
    fe = gas.evaluate(exported, "GAS", ["FE"], t, [[1.]])
    np.testing.assert_allclose(fe, gas.partition_properties(t, block, r, 410000., 149.),
                               atol=2e-8, rtol=1e-12)
    carbon = gas.evaluate(exported, "GAS", ["C"], t, [[1.]])
    original_carbon = gas.evaluate(load_database("LC-steels-thermo.xml"), "GAS", ["C"], t, [[1.]])
    np.testing.assert_allclose(carbon, original_carbon, atol=1e-9, rtol=0)
    assert max(gas.check_mixed_gas(exported, t, fe, carbon, r).values()) < 2e-8


def test_affine_calibration_uses_liquid_relative_g_and_h(gas):
    t = 3133.345
    r = float(v.R)
    block = {"theta_K": [0., 600.], "degeneracy": [9, 7], "T_ref_K": 298.15}
    rows = {"GM_VAP": (np.array([t]), np.array([0.])),
            "HM_VAP": (np.array([t]), np.array([349585.]))}
    liq = np.array([-250000., 130000., 0., 0.])
    baseline = gas.partition_properties(t, block, r)[0]
    result = gas.calibrate(rows, t, liq, baseline)
    assert result["rank"] == 2
    after = gas.partition_properties(t, block, r, result["delta_H"], result["delta_S"])[0]
    assert after[0] == pytest.approx(liq[0], rel=0., abs=1e-8)
    assert after[1] - liq[1] == pytest.approx(349585., rel=0., abs=1e-8)
    assert after[3] == baseline[3]
