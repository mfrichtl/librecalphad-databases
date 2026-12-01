"""Shared fit behavior and phase wiring at the two Fe entry points."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest

from librecalphad_databases import fe_cp_fit


FE_DIR = Path(__file__).resolve().parents[1] / "librecalphad_databases/LC-steels_validation/FE"


def _inputs(tmp_path, phase, magnetic_p):
    datasets = tmp_path / "datasets"
    datasets.mkdir()
    models = tmp_path / "models.json"
    other = "FCC_A1" if phase == "BCC_A2" else "BCC_A2"
    models.write_text(json.dumps({
        phase: {"xiong": {"p": [magnetic_p, "fix"], "beta": [2.2, "fix"], "Tc": [1043., "fix"]}},
        other: {"unselected": True},
    }))
    data = {
        "phases": [phase], "components": ["FE", "VA"], "output": "CPM",
        "conditions": {"P": "101325", "T": "300"},
        "solver": {"mode": "manual", "sublattice_site_ratios": [1, 3],
                   "sublattice_configurations": [["FE", "VA"]]},
        "values": [[["20."]]], "reference": "Synthetic input",
    }
    (datasets / "nested").mkdir()
    for name, fields in {
        "nested/second": {},
        "active": {},
        "disabled": {"disabled": True, "values": "ignored"},
        "other": {"phases": [other], "values": "ignored"},
        "reversed": {"components": ["VA", "FE"], "values": "ignored"},
        "enthalpy": {"output": "HM", "values": "ignored"},
    }.items():
        (datasets / f"{name}.json").write_text(json.dumps({**data, **fields}))
    return datasets, models


@pytest.mark.parametrize("phase,magnetic_p", [("BCC_A2", 0.37), ("FCC_A1", 0.25)])
def test_entry_point_uses_only_its_phase_and_saves_a_detached_candidate(tmp_path, phase, magnetic_p):
    datasets, models = _inputs(tmp_path, phase, magnetic_p)
    output = tmp_path / "review"
    before = {path: path.read_bytes() for path in tmp_path.rglob("*.json")}
    working = tmp_path / "unrelated"
    working.mkdir()
    script = tmp_path / f"FE-fit-{phase[:3].lower()}.py"
    script.write_bytes((FE_DIR / script.name).read_bytes())
    result = subprocess.run(
        [sys.executable, "-B", str(script), "--datasets", str(datasets), "--models",
         str(models), "--output-dir", str(output), "--normalization-basis", "declared basis"],
        cwd=working, text=True, capture_output=True, check=False,
    )
    assert result.returncode == 0, result.stderr
    assert "Unapproved candidate" in result.stdout
    assert not list(working.iterdir())
    assert all(path.read_bytes() == raw for path, raw in before.items())
    snapshot = json.loads((output / "candidate.json").read_text())
    assert snapshot["outcome"] == "not_optimized"
    assert snapshot["coefficients"]["xiong"]["p"] == magnetic_p
    caller = snapshot["provenance"]["caller"]
    assert caller["driver"] == script.name
    assert caller["target"] == {"phase": phase, "constituent_array": [["FE"], ["VA"]]}
    assert caller["sources"] == [
        {"dataset": name, "sha256": hashlib.sha256(before[datasets / name]).hexdigest()}
        for name in ("active.json", "nested/second.json")
    ]
    assert caller["models_source"]["sha256"] == hashlib.sha256(before[models]).hexdigest()
    assert (output / "manifest.json").is_file()
    assert not (output / ".incomplete").exists()


def test_magnetic_convention_refuses_a_conflicting_p_before_output(tmp_path):
    datasets, models = _inputs(tmp_path, "BCC_A2", 0.25)
    original = models.read_bytes()
    output = tmp_path / "review"
    with pytest.raises(ValueError, match="BCC Xiong p must be fixed at 0.37"):
        fe_cp_fit.run_candidate_fit(datasets, models, output, phase="BCC_A2", magnetic_p=0.37)
    assert models.read_bytes() == original
    assert not output.exists()


def test_malformed_selected_data_cannot_be_silently_dropped(tmp_path):
    datasets, models = _inputs(tmp_path, "BCC_A2", 0.37)
    active = datasets / "active.json"
    data = json.loads(active.read_text())
    active.write_text(json.dumps({**data, "values": [[1., 2.]]}))
    output = tmp_path / "review"
    with pytest.raises(ValueError, match="active.json: CPM values must have shape"):
        fe_cp_fit.run_candidate_fit(datasets, models, output, phase="BCC_A2", magnetic_p=0.37)
    assert not output.exists()


def test_existing_output_is_refused(tmp_path):
    datasets, models = _inputs(tmp_path, "BCC_A2", 0.37)
    with pytest.raises(FileExistsError, match="existing paths are refused"):
        fe_cp_fit.run_candidate_fit(datasets, models, tmp_path, phase="BCC_A2", magnetic_p=0.37)


def test_entry_point_import_and_help_need_no_scientific_or_plugin_imports():
    script = FE_DIR / "FE-fit-bcc.py"
    code = """
import sys
import runpy

class BlockScientificImports:
    def find_spec(self, name, *args):
        if name.split('.')[0] in {'libreCalphad', 'espei', 'pycalphad', 'numpy'}:
            raise AssertionError(name)

sys.meta_path.insert(0, BlockScientificImports())
driver = runpy.run_path(sys.argv[1])
driver['main'](['--help'])
"""
    result = subprocess.run(
        [sys.executable, "-B", "-c", code, str(script)],
        text=True, capture_output=True, check=False,
    )
    assert result.returncode == 0, result.stderr
    assert "--output-dir" in result.stdout


def test_failed_fit_writes_review_evidence_before_the_nonzero_exit(tmp_path):
    datasets, models = _inputs(tmp_path, "BCC_A2", 0.37)
    active = datasets / "active.json"
    data = json.loads(active.read_text())
    active.write_text(json.dumps({**data, "values": [[["NaN"]]]}))
    output = tmp_path / "review"

    def run(*args, **kwargs):
        return fe_cp_fit.run_candidate_fit(*args, phase="BCC_A2", magnetic_p=0.37, **kwargs)

    assert fe_cp_fit.main(
        ["--datasets", str(datasets), "--models", str(models), "--output-dir", str(output)],
        phase="BCC_A2", run=run, description=None,
    ) == 1
    assert json.loads((output / "candidate.json").read_text())["outcome"] == "invalid"
    assert (output / "manifest.json").is_file()
