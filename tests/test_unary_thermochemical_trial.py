"""Disposable plugin generation with isolated unary fixtures, never live inputs."""

import base64
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import re

import pytest
from pycalphad import Database, variables as v

from libreCalphad.fitting import fit_heat_capacity_candidate, save_candidate
from librecalphad_databases.thermochemical import load_unary_thermochemical_data
from librecalphad_databases.unary_trial import (
    run_unary_thermochemical_trial,
)


PLUGIN = '''from pathlib import Path
import json
import symengine as se
from pycalphad import variables as v
from libreCalphad.models.energy import create_espei_custom_refstate_stable
registry = json.loads(Path(__file__).with_name("LCRefstates.json").read_text())
LCRefStateSER = json.loads(Path(__file__).with_name("LCSERparams.json").read_text())
LCRefStateStable = {}
LCRefState = {}
for key, value in registry.items():
    if "-" not in key:
        LCRefStateStable[key] = create_espei_custom_refstate_stable(value)
    else:
        element, phase = key.split("-", 1)
        LCRefState[element, phase] = (se.Piecewise(
            (se.Symbol(value), se.And(v.T > 0, v.T < 10000)), (0, True)
        ) if isinstance(value, str) else create_espei_custom_refstate_stable(value))
'''


@pytest.mark.parametrize(("reference_phase", "reference_temperature", "error"), [
    ("LIQUID", 298.15, None),
    ("FCC_A1", 298.15, "requires a same-phase LIQUID reference"),
    ("LIQUID", 300, "disagrees with the declared increment reference 298.15 K"),
])
def test_unary_drop_reference_must_match_declaration(
    tmp_path, reference_phase, reference_temperature, error
):
    record = {
        "components": ["AL"], "phases": ["LIQUID"], "output": "DH",
        "reference": "fixture",
        "solver": {"mode": "manual", "sublattice_site_ratios": [1],
                   "sublattice_configurations": [["AL"]]},
        "conditions": {"T": [1000], "P": 101325},
        "values": [[[30000]]],
        "source": {"reference_phase": reference_phase,
                   "reference_temperature_K": reference_temperature},
    }
    (tmp_path / "drop.json").write_text(json.dumps(record))
    target = dict(phase="LIQUID", components=["AL"], configuration=["AL"],
                  site_ratios=[1], increment_reference_temperature=298.15)
    if error is not None:
        with pytest.raises(ValueError, match=error):
            load_unary_thermochemical_data(tmp_path, **target)
    else:
        result = load_unary_thermochemical_data(tmp_path, **target)
        row, = result["observations"]
        assert row["output"] == "DH" and row["reference_temperature"] == 298.15


@pytest.fixture
def trial(tmp_path, request):
    inputs = tmp_path / "sources"
    inputs.mkdir()
    models = {"BCC_A2": {"einstein": {"theta": [300., "fix"]},
                          "offset": {"HM": [10., "fix"], "SM": [2., "fix"]}}}
    models_file = inputs / "models.json"
    models_file.write_text(json.dumps(models))
    registry = inputs / "LCRefstates.json"
    registry.write_text(json.dumps({"FE": {"offset": {"HM": [999.]}},
                                    "FE-BCC_A2": "STALE",
                                    "FE-FCC_A1": {"offset": {"HM": [321.]}}}))
    ser = inputs / "LCSERparams.json"
    ser.write_text(json.dumps({"FE": {"phase": "BCC_A2", "mass": 55.845,
                                     "H298": 0., "S298": 27.28}}))
    plugin = inputs / "refstate.py"
    plugin.write_text(PLUGIN)
    seed = inputs / "seed.xml"
    dbf = Database()
    dbf.elements.update(["FE", "VA"])
    dbf.species.update([v.Species("FE"), v.Species("VA")])
    dbf.add_phase("BCC_A2", {}, [1, 3])
    dbf.add_phase_constituents("BCC_A2", [["FE"], ["VA"]])
    dbf.add_parameter("G", "BCC_A2", [["FE"], ["VA"]], 0, 777)
    dbf.add_phase("FCC_A1", {}, [1, 1])
    dbf.add_phase_constituents("FCC_A1", [["FE"], ["VA"]])
    dbf.add_parameter("G", "FCC_A1", [["FE"], ["VA"]], 0, 123)
    dbf.symbols["GHSERFE"] = 999
    dbf.refstates["FE"] = {"phase": "BCC_A2", "mass": 55.845,
                           "H298": 7., "S298": 8.}
    dbf.to_file(seed)
    datasets = inputs / "datasets"
    datasets.mkdir()

    def dataset(output, temperatures, values, **extra):
        return {"phases": ["BCC_A2"], "components": ["FE", "VA"],
                "output": output, "reference": "fixture",
                "solver": {"mode": "manual", "sublattice_site_ratios": [1, 3],
                           "sublattice_configurations": [["FE", "VA"]]},
                "conditions": {"T": temperatures, "P": 101325},
                "values": [[[value] for value in values]], **extra}

    records = [dataset("CPM", [0., 300., 600.], [0., 20., 23.]),
               dataset("GM", [300.], [-10000.]),
               dataset("SM", [300.], [50.]),
               dataset("DH", [300., 600.], [45., 9000.]),
               dataset("DS", [300., 600.], [0.1, 25.])]
    for i, record in enumerate(records):
        (datasets / f"{i}.json").write_text(json.dumps(record))
    (datasets / "disabled.json").write_text(json.dumps(
        dataset("HM", [300.], [0], disabled=True)))
    (datasets / "interphase.json").write_text(json.dumps(
        dataset("DH-BCC_A2-FCC_A1", [1184.], [900.], phases=["BCC_A2", "FCC_A1"])))
    candidate_target = {"phase": "BCC_A2", "constituent_array": [["FE"], ["VA"]]}
    selected = getattr(request, "param", None) == "selection_record"
    candidate = fit_heat_capacity_candidate(
        [records[0]], models["BCC_A2"], normalization_basis="fixture basis",
        provenance={"arm": "nelder_mead_scaled"} if selected else {"target": candidate_target},
    )
    if selected:
        provenance = candidate.to_dict()["provenance"]
        provenance["selection_record"] = {
            "target": {**candidate_target, "site_ratios": [1, 3]},
        }
        candidate = replace(candidate, provenance=provenance)
    bundle = tmp_path / "candidate"
    save_candidate(candidate, bundle)
    config = {
        "candidate_directory": str(bundle), "models_file": str(models_file),
        "registry_file": str(registry), "ser_file": str(ser),
        "seed_database": str(seed), "plugin_source": str(plugin),
        "datasets_directory": str(datasets),
        "target": {"element": "FE", "phase": "BCC_A2", "components": ["FE", "VA"],
                   "configuration": ["FE", "VA"], "site_ratios": [1, 3],
                   "stable_symbol": "GHSERFE"},
        "scales": {"GM": 1000., "HM": 1000., "SM": 1., "DH": 1000., "DS": 1.},
        "review_reason": "isolated test", "reference_convention": "fixture fixed zero",
        "normalization_basis": "fixture per mole atoms",
        "increment_reference_temperature": 298.15, "trusted_inputs": True,
        "grid": [1., 298.15, 300., 600., 1000.], "pressure": 101325.,
    }
    return config, tmp_path / "trial", dataset, inputs


@pytest.mark.parametrize("trial", ["selection_record"], indirect=True)
def test_real_fresh_process_trial_calibrates_and_preserves_all_inputs(
    trial, monkeypatch
):
    monkeypatch.setenv("PYTHONWARNINGS", "error")
    config, output, _, sources = trial
    original = {p: p.read_bytes() for p in sources.rglob("*") if p.is_file()}
    original.update({p: p.read_bytes()
                     for p in Path(config["candidate_directory"]).rglob("*") if p.is_file()})
    result = run_unary_thermochemical_trial(config, output)
    assert result["offset_status"] == "determined"
    assert result["offsets"]["rank"] == 2
    assert result["candidate_outcome"] == "not_optimized"
    assert result["correction_verification"]["max_absolute_Cp_change"] < 1e-8
    assert all(value < 1e-7 for value in result["correction_verification"][
        "max_absolute_affine_transfer_error_by_output"].values())
    assert all(value["max_absolute_difference"] < 1e-8
               for value in result["baseline_roundtrip_by_output"].values())
    fit = json.loads((output / "offset-fit.json").read_text())
    assert fit["by_output"]["GM"]["after"]["rmse"] < 1e-7
    assert fit["by_output"]["SM"]["after"]["rmse"] < 1e-8
    for prop in ("DH", "DS"):
        assert fit["by_output"][prop]["before"] == fit["by_output"][prop]["after"]
    baseline = json.loads((output / "baseline/evaluation.json").read_text())
    assert baseline["generation"]["seed_SER"]["H298"] == 7
    assert baseline["generation"]["plugin_SER"]["H298"] == 0
    assert baseline["generation"]["removed_target_G_records"] == 1
    assert baseline["rows"][0]["predicted"] is None  # T=0 remains explicitly unchecked
    assert (output / "manifest.json").is_file()
    assert not (output / ".incomplete").exists()
    assert len(list((output / "plots").glob("*.png"))) == 7
    html = (output / "report.html").read_text(encoding="utf-8")
    assert not (output / "report.md").exists()
    encoded_plots = re.findall(r'src="data:image/png;base64,([^"]+)"', html)
    assert len(encoded_plots) == 7
    for encoded, name in zip(encoded_plots, (
        "CPM", "GM", "HM", "SM", "DH", "DS", "Cp_export_error",
    )):
        assert base64.b64decode(encoded, validate=True) == (
            output / "plots" / f"{name}.png").read_bytes()
    manifest = json.loads((output / "manifest.json").read_text())
    assert manifest["files"]["report.html"]["sha256"] == hashlib.sha256(
        (output / "report.html").read_bytes()).hexdigest()
    assert "report.md" not in manifest["files"]
    assert (Path(config["candidate_directory"]) / "report.md").is_file()
    for stage in ("baseline", "corrected"):
        registry = json.loads((output / stage / "plugin/LCRefstates.json").read_text())
        assert registry["FE-BCC_A2"] == "GHSERFE"
        assert registry["FE-FCC_A1"] == {"offset": {"HM": [321.]}}
        dbf = Database(output / stage / "database.xml")
        assert float([p for p in dbf._parameters.all()
                      if p["phase_name"] == "FCC_A1"][0]["parameter"]) == 123
    assert all(p.read_bytes() == raw for p, raw in original.items())


@pytest.mark.parametrize("trial", ["selection_record"], indirect=True)
def test_selection_site_ratio_mismatch_creates_no_outputs(trial):
    config, output, _, _ = trial
    config["target"]["site_ratios"] = [1, 1]
    with pytest.raises(ValueError, match=r"selection_record.target.site_ratios"):
        run_unary_thermochemical_trial(config, output)
    assert not output.exists()


def test_candidate_tampering_and_existing_destinations_are_refused(trial):
    config, output, _, _ = trial
    path = Path(config["candidate_directory"]) / "candidate.json"
    path.write_text(path.read_text() + " ")
    with pytest.raises(ValueError, match="verification"):
        run_unary_thermochemical_trial(config, output)
    assert not output.exists()
    output.mkdir()
    with pytest.raises(ValueError, match="new"):
        run_unary_thermochemical_trial(config, output)


def _nonconverged(config):
    directory = Path(config["candidate_directory"])
    path = directory / "candidate.json"
    data = json.loads(path.read_text())
    data["outcome"] = "not_converged"
    data["optimizer"] = {
        "performed": True, "success": False, "status": 2, "message": "Limit.",
        "method": "Nelder-Mead", "iterations": 1, "evaluations": 3,
    }
    path.write_text(json.dumps(data))
    manifest = json.loads((directory / "manifest.json").read_text())
    manifest["candidate_outcome"] = "not_converged"
    manifest["files"]["candidate.json"]["sha256"] = hashlib.sha256(
        path.read_bytes()).hexdigest()
    (directory / "manifest.json").write_text(json.dumps(manifest))


def test_nonconverged_candidate_requires_acknowledgment(trial):
    config, output, _, _ = trial
    _nonconverged(config)
    with pytest.raises(ValueError, match="Non-converged"):
        run_unary_thermochemical_trial(config, output)
    assert not output.exists()


def test_only_increment_data_cannot_generate_corrected_database(trial):
    config, output, _, _ = trial
    for name in ("1.json", "2.json"):
        path = Path(config["datasets_directory"]) / name
        data = json.loads(path.read_text())
        data["disabled"] = True
        path.write_text(json.dumps(data))
    result = run_unary_thermochemical_trial(config, output)
    assert result["offset_status"] == "underdetermined"
    assert result["offsets"]["rank"] == 0
    assert not (output / "corrected").exists()
    assert (output / "manifest.json").exists()
    assert "underdetermined" in (output / "report.html").read_text()


def test_stable_trial_export_does_not_accept_two_state_models():
    from libreCalphad.fitting.heat_capacity import snapshot_heat_capacity_models
    from librecalphad_databases.unary_trial import _export_models

    models = {"two-state": {"expression": "a+b*T", "a": [11000., "fix"],
                            "b": [-3.2, "fix"]}}
    snapshot = {
        "coefficients": {"two-state": {"a": 11000., "b": -3.2}},
        "provenance": {"model_configuration": snapshot_heat_capacity_models(models)},
    }
    with pytest.raises(NotImplementedError, match="two-state"):
        _export_models(snapshot, models)
