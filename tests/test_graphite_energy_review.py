"""Graphite-only calibration entry point and source protections."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys



DRIVER = (Path(__file__).resolve().parents[1] / "librecalphad_databases" / "LC-steels_validation"
          / "C" / "C-review-graphite.py")


def invoke(*args):
    return subprocess.run(
        [sys.executable, "-B", str(DRIVER), *map(str, args)],
        capture_output=True, text=True, check=False,
    )


def test_calibration_refuses_tampered_baseline_before_writing(tmp_path):
    baseline = tmp_path / "baseline"
    baseline.mkdir()
    initial = b'{"baseline": true}'
    name = "source-rows.json"
    (baseline / name).write_bytes(b'{"baseline": false}')
    (baseline / "manifest.json").write_text(json.dumps({
        "completion_status": "complete",
        "files": {name: {"sha256": hashlib.sha256(initial).hexdigest()}},
    }))
    output = tmp_path / "output"
    result = invoke("--calibrate-enthalpy-reference", baseline,
                    "--output-dir", output, "--trusted-inputs")
    assert result.returncode != 0
    assert f"Bundle hash/path verification failed: {name}" in result.stderr
    assert not output.exists()
