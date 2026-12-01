"""File/CLI integration uses synthetic FE inputs, never live assessment files."""

from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path
import re
import runpy
import shlex

from pycalphad import Database, variables as v
import pytest
import symengine as se

from librecalphad_databases.endmember_audit_runner import (
    run_endmember_audit,
)


SCRIPT = (Path(__file__).resolve().parents[1]
          / "librecalphad_databases/LC-steels_validation/FE/audit_export.py")
EXAMPLES = Path(__file__).resolve().parents[1] / "examples/endmember_export_audit"


@pytest.fixture
def driver():
    return runpy.run_path(str(SCRIPT))


def check(name, kind, **options):
    return {"check_id": name, "target": "bcc", "kind": kind, "options": options}


@pytest.fixture
def bundle(tmp_path, driver):
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    models = {
        # ln(e)=1 is exactly representable across the synthetic XML round-trip.
        "einstein": {"theta": [math.e, "fit", 7]},
        "offset": {"HM": [100, "fix"], "SM": [2, "fix"]},
        "xiong": {"beta": [2.0], "Tc": [1000.0], "p": [0.25]},
        "two-state": {"expression": "a + b*T", "a": [10000.0], "b": [5.0],
                      "symbols": ["WRONG"], "variable_values": [999, 888]},
    }
    fitted = {"FE": {"BCC_A2": models}, "UNRELATED": {}}
    registry = {"FE": deepcopy(models), "FE-BCC_A2": "GHSERFE"}
    (inputs / "fit.json").write_text(json.dumps(fitted))
    (inputs / "registry.json").write_text(json.dumps(registry))
    db = Database()
    db.elements.update(("FE", "VA"))
    db.species.update((v.Species("FE"), v.Species("VA")))
    db.add_phase("BCC_A2", {"ihj_magnetic_structure_factor": 0.25,
                            "ihj_magnetic_afm_factor": 0}, (1, 1))
    db.add_phase_constituents("BCC_A2", [["FE"], ["VA"]])
    for kind, value in (("THETA", 1.0), ("BMAGN", 2.0), ("TC", 1000.0),
                        ("GD", 10000.0 + 5.0 * v.T)):
        expression = se.Piecewise(
            (value, se.And(v.T >= 0, v.T < 10000.0)), (0, True)
        )
        db.add_parameter(kind, "BCC_A2", (("FE",), ("VA",)), 0,
                         expression)
    db.to_file(inputs / "seed.xml")
    checks = [
        check("registry.model", "registry_model", registry_key="FE", model="einstein"),
        check("registry.theta", "registry_parameter", registry_key="FE",
              model="einstein", parameter="theta"),
        check("registry.expression", "registry_parameter", registry_key="FE",
              model="two-state", parameter="expression", value_kind="literal"),
        check("registry.alias", "registry_alias", registry_key="FE-BCC_A2",
              expected_alias="GHSERFE"),
    ]
    for label in ("plugin.stable", "consumer.stable"):
        checks.append(check(
            label, "runtime_reference", registry_key="FE", runtime_key="FE",
            runtime_name=label, builder="LCRefState.models",
            expectation_basis="existing LC model builder; synthetic offsets",
            comparison="symbolic_structure",
        ))
    checks.append(check(
        "plugin.alias", "runtime_reference", registry_key="FE-BCC_A2",
        runtime_key=["FE", "BCC_A2"], runtime_name="plugin.phase",
        builder="LCRefState.alias_0_10000",
        expectation_basis="explicit alias mask 0<T<10000.0; zero elsewhere",
        comparison="symbolic_structure",
    ))
    for kind in ("THETA", "BMAGN", "TC", "GD"):
        options = {
            "parameter_type": kind, "temperature_bounds": [0, 10000.0],
            "normalization_basis": "synthetic raw parameter convention; no scaling",
        }
        if kind == "GD":
            options["parser"] = "trusted_sympy"
        checks.append(check(f"native.{kind}", "native_parameter", **options))
    checks.extend([
        check("native.p", "native_magnetic_p",
              hint_name="ihj_magnetic_structure_factor",
              expectation_basis="synthetic named fitted p versus selected hint"),
        check("native.activation", "native_phase_hint",
              hint_name="ihj_magnetic_afm_factor", expected=0,
              expectation_basis="declared Xiong activation; not formula validation"),
        check("thermodynamics.Cp", "not_checked"),
    ])
    config = {
        "schema_version": "1.0",
        "inputs": {"fitted_parameters": "inputs/fit.json",
                   "registry": "inputs/registry.json", "seed": "inputs/seed.xml"},
        "targets": [{"id": "bcc", "phase": "BCC_A2",
                     "constituent_array": [["FE"], ["VA"]],
                     "fit_path": ["FE", "BCC_A2"]}],
        "checks": checks, "provenance": {"purpose": "synthetic test only"},
    }
    config_path = tmp_path / "audit-plan.json"
    config_path.write_text(json.dumps(config))
    tables = {
        "plugin.stable": {"FE": driver["_models"](registry["FE"])},
        "consumer.stable": {"FE": driver["_models"](registry["FE"])},
        "plugin.phase": {("FE", "BCC_A2"): driver["_alias_0_10000"]("GHSERFE")},
    }
    return config_path, config, fitted, registry, db, tables


def save_plan(bundle):
    path, config, *_ = bundle
    path.write_text(json.dumps(config))
    return path


def test_file_driver_combines_all_layers_without_modifying_sources(
    bundle, driver, tmp_path, monkeypatch
):
    path, config, _, _, _, tables = bundle
    sources = {
        source: source.read_bytes()
        for source in (path, *(path.parent / "inputs").iterdir())
    }
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    output = tmp_path / "reports" / "first"
    report = driver["audit_fe_export"](path, output, runtime_tables=tables)
    assert report["summary"]["counts"]["passed"] == 13
    assert report["summary"]["counts"]["not_checked"] == 1
    assert report["summary"]["complete"] is False
    assert report["findings"][-1]["code"] == "AUDIT_CHECK_NOT_RUN"
    assert json.loads((output / "audit.json").read_text()) == report
    assert sorted(item.name for item in output.iterdir()) == ["audit.json"]
    assert all(source.read_bytes() == content for source, content in sources.items())
    assert list(elsewhere.iterdir()) == []
    provenance = report["provenance"]
    assert provenance["configuration"]["sha256"] == hashlib.sha256(
        sources[path]
    ).hexdigest()
    for role, relative in config["inputs"].items():
        assert provenance["sources"][role]["sha256"] == hashlib.sha256(
            sources[path.parent / relative]
        ).hexdigest()
    assert provenance["sources"]["seed"]["format"] == "xml"
    assert provenance["versions"]["python"]
    assert "ESPEI" in provenance["versions"]
    assert provenance["declared"] == {"purpose": "synthetic test only"}
    assert str(tmp_path) not in json.dumps(report)


def test_missing_runtime_tables_remain_not_checked_not_rebuilt(
    bundle, driver, tmp_path
):
    path, *_ = bundle
    report = driver["audit_fe_export"](path, tmp_path / "report")
    runtime = [item for item in report["findings"]
               if item["check_id"].startswith(("plugin.", "consumer."))]
    assert len(runtime) == 3
    assert all(item["status"] == "not_checked" for item in runtime)
    assert all(item["code"] == "RUNTIME_INPUT_NOT_SUPPLIED" for item in runtime)
    assert report["provenance"]["runtime_tables_supplied"] == []


def test_tdb_seed_is_loaded_from_the_hashed_snapshot(bundle, driver, tmp_path):
    path, config, fitted, _, seed, _ = bundle
    config["inputs"]["seed"] = "inputs/seed.tdb"
    config["checks"] = [check(
        "native.BMAGN", "native_parameter", parameter_type="BMAGN",
        temperature_bounds=[0, 10000.0], normalization_basis="synthetic raw beta",
    )]
    seed.to_file(path.parent / "inputs" / "seed.tdb")
    report = driver["audit_fe_export"](save_plan(bundle), tmp_path / "report")
    assert report["provenance"]["sources"]["seed"]["format"] == "tdb"
    assert report["scope"][0]["check_id"] == "native.BMAGN"
    direct = run_endmember_audit(
        config, fitted_parameters=fitted,
        seed=Database(path.parent / "inputs" / "seed.tdb"),
    )
    assert report["findings"] == direct["findings"]


def test_documented_example_cli_reports_incomplete_without_modifying_plan(
    driver, tmp_path, capsys, monkeypatch
):
    example = EXAMPLES / "audit_export.example.json"
    original = example.read_bytes()
    output = tmp_path / "example-run"
    guide = (EXAMPLES / "README.md").read_text()
    snippet = re.search(r"```sh\n(.*?)\n```", guide, flags=re.DOTALL).group(1)
    command = shlex.split(snippet.replace("\\\n", ""))
    repository = Path(__file__).resolve().parents[1]
    assert command[0] == "python"
    assert (repository / command[1]).resolve() == SCRIPT
    args = command[2:]
    assert (repository / args[args.index("--config") + 1]).resolve() == example
    args[args.index("--output-dir") + 1] = str(output)
    monkeypatch.chdir(repository)
    code = driver["main"](args)
    assert code == 1
    assert capsys.readouterr().out.startswith("incomplete:")
    report = json.loads((output / "audit.json").read_text())
    assert report["summary"]["counts"]["not_checked"] == len(report["scope"])
    assert example.read_bytes() == original


def test_existing_output_cannot_overwrite_inputs_or_reports(bundle, driver, tmp_path):
    path, *_ = bundle
    existing = tmp_path / "report"
    existing.mkdir()
    original = existing / "audit.json"
    original.write_text("keep this report")
    for output in (existing, path.parent, path.parent / "inputs"):
        with pytest.raises(FileExistsError):
            driver["audit_fe_export"](path, output)
    assert original.read_text() == "keep this report"


def test_selected_infinite_bounds_reach_comparison_and_runtime_builders(
    bundle, driver, tmp_path
):
    path, config, fitted, registry, _, tables = bundle
    model = {"expression": "a*T", "a": [2], "temp_bounds": [0, float("inf")]}
    fitted["FE"]["BCC_A2"]["symbolic"] = deepcopy(model)
    registry["FE"]["symbolic"] = deepcopy(model)
    config["checks"].append(check(
        "registry.bounds", "registry_parameter", registry_key="FE",
        model="symbolic", parameter="temp_bounds", value_kind="literal",
    ))
    for name, data in (("fit", fitted), ("registry", registry)):
        (path.parent / "inputs" / f"{name}.json").write_text(json.dumps(data))
    for label in ("plugin.stable", "consumer.stable"):
        tables[label]["FE"] = driver["_models"](registry["FE"])
    report = driver["audit_fe_export"](
        save_plan(bundle), tmp_path / "report", runtime_tables=tables
    )
    assert report["summary"]["counts"]["passed"] == 14
    bounds = report["findings"][-1]
    assert bounds["expected"] == bounds["observed"] == [
        0, {"kind": "nonfinite", "value": "Infinity"},
    ]
    json.dumps(report, allow_nan=False)


def test_generic_runner_preserves_compound_targets_and_nested_runtime_keys():
    config = {
        "schema_version": "1.0",
        "inputs": dict.fromkeys(("fitted_parameters", "registry", "seed")),
        "targets": [], "checks": [],
    }
    runtime = {}
    for index, constituents in enumerate(([["AL"], ["NI"]], [["NI"], ["AL"]])):
        name = str(index)
        config["targets"].append({
            "id": name, "phase": "B2", "constituent_array": constituents,
            "fit_path": [],
        })
        key = ("B2", tuple(tuple(row) for row in constituents))
        runtime[key] = se.Integer(index + 1)
        config["checks"].append({
            "check_id": "runtime.reference", "target": name,
            "kind": "runtime_reference", "options": {
                "registry_key": "explicit-compound",
                "runtime_key": ["B2", constituents],
                "runtime_name": "synthetic", "builder": "constant",
                "expectation_basis": "explicit synthetic expression per endmember",
                "comparison": "symbolic_structure",
            },
        })
    report = run_endmember_audit(
        config, registry={"explicit-compound": {"value": 1}},
        runtime_tables={"synthetic": runtime},
        builders={"constant": lambda row: row["value"]},
    )
    assert report["summary"]["counts"]["passed"] == 1
    assert report["summary"]["counts"]["failed"] == 1
    assert report["findings"][0]["target"] != report["findings"][1]["target"]
