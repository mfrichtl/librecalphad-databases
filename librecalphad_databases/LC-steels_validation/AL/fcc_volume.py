"""Implement and check Lu's atmospheric FCC Al volume in a detached unary XML."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import shutil

import numpy as np
import pycalphad
from pycalphad import Database, Model, calculate, variables as v
from symengine import And, Piecewise

from librecalphad_databases.db_utils import write_database_xml
from librecalphad_databases.endmember_implementation import verify_implementation_roundtrip
from librecalphad_databases.validation import check_integrity


PHASE = "FCC_A1"
COMPONENTS = ("AL", "VA")
PRESSURE = 101325
TEMPERATURE_RANGE = (298.15, 933.47)  # Half-open review window for stable FCC Al.
MODEL_RECORD = "AL-VOLUME_MODEL_V0-FCC_A1-Lu2005-atmospheric-table-1.json"
OBSERVATIONS = {
    "AL-VM-FCC_A1-Lu2005-atmospheric-a3b-cornish1965.json": ("VM", 101325, 5),
    "AL-VM-FCC_A1-Leitner2017-fig-1-pulse-heating.json": ("VM", 230000, 43),
    "AL-ALPHA_LINEAR-FCC_A1-Lu2005-atmospheric-a3a-aip.json": ("ALPHA_LINEAR", 101325, 5),
    "AL-ALPHA_LINEAR-FCC_A1-Lu2005-atmospheric-a3a-tprc.json": ("ALPHA_LINEAR", 101325, 8),
}


def read_coefficients(record_path: Path) -> dict[str, float]:
    """Read the unshifted atmospheric Table 1 pair in SI; omitted terms are zero."""
    record = json.loads(record_path.read_bytes())
    if (record["phases"], record["components"], record["output"], record["bibtex"],
        record["conditions"], record["source"]["locator"]) != (
        [PHASE], ["AL"], "VOLUME_MODEL_V0", "LuSellebySundman2005Volume",
        {"P": PRESSURE, "T": -1}, "Table 1, row 2",
    ):
        raise ValueError("Expected the archived Lu 2005 atmospheric Table 1 row for FCC Al")
    source = record["source"]["parameters_si"]
    coefficients = {name: 0.0 if source[name] is None else float(source[name])
                    for name in ("V0", "a", "b", "c", "d")}
    if (not all(np.isfinite(list(coefficients.values()))) or coefficients["V0"] <= 0
            or coefficients["V0"] != record["values"][0][0][0]):
        raise ValueError("Invalid atmospheric FCC Al volume coefficients")
    return coefficients


def volume_and_expansivity(temperature, coefficients: dict[str, float]):
    """Return ambient V_m in m³/mol Al and volumetric expansivity in K⁻¹."""
    t = np.asarray(temperature, dtype=float)
    low, high = TEMPERATURE_RANGE
    if not np.all((low <= t) & (t < high)):
        raise ValueError(f"FCC Al volume review requires {low} <= T < {high} K")
    a, b, c, d = (coefficients[name] for name in ("a", "b", "c", "d"))
    va = a*t + b*t**2/2 + c*t**3/3 - d/t
    return coefficients["V0"] * np.exp(va), a + b*t + c*t**2 + d/t**2


def _unary_database():
    # Isolated AL:VA mapping. ELEMENT reference metadata are placeholders;
    # the fixture has no assessed G, THETA, or unary Gibbs reference.
    return Database(
        "ELEMENT AL FCC_A1 26.98 0 0 !\n"
        "ELEMENT VA VACUUM 0 0 0 !\n"
        "TYPE_DEFINITION % SEQ * !\n"
        "PHASE FCC_A1 % 2 1 1 !\n"
        "CONSTITUENT FCC_A1 :AL:VA: !"
    )


def _add_volume(database, coefficients):
    a, b, c, d = (coefficients[name] for name in ("a", "b", "c", "d"))
    va = a*v.T + b*v.T**2/2 + c*v.T**3/3 - d/v.T
    lower, upper = TEMPERATURE_RANGE
    interval = And(v.T >= lower, v.T < upper)
    for parameter, value in (("V0", coefficients["V0"]), ("VA", va)):
        database.add_parameter(
            parameter, PHASE, [["AL"], ["VA"]], 0, Piecewise((value, interval), (0, True)),
        )


def _calculate(database, t, pressure, output):
    return calculate(database, COMPONENTS, PHASE, points=[[1., 1.]],
                     T=t, P=pressure, output=output)[output].values.reshape(-1)


def _check_model(database, baseline, t, coefficients):
    volume, alpha = volume_and_expansivity(t, coefficients)
    alpha_derivative = coefficients["b"] + 2*coefficients["c"]*t - 2*coefficients["d"]/t**3
    model = Model(database, COMPONENTS, PHASE)
    site = {fraction: 1.0 for fraction in model.site_fractions}
    derivative = model.GM.diff(v.P).xreplace(site)
    vm = model.VM.xreplace(site)
    alpha_native = vm.diff(v.T)/vm
    np.testing.assert_allclose([float(derivative.subs({v.T: x})) for x in t], volume, rtol=1e-10, atol=0)
    np.testing.assert_allclose([float(alpha_native.subs({v.T: x})) for x in t], alpha, rtol=1e-10, atol=0)
    for pressure in (PRESSURE, 100000, 230000):
        delta = pressure - PRESSURE
        np.testing.assert_allclose(_calculate(database, t, pressure, "VM"), volume, rtol=1e-10, atol=0)
        expected = {
            "GM": delta*volume,
            "HM": delta*volume*(1-t*alpha),
            "SM": -delta*volume*alpha,
            "CPM": -delta*t*volume*(alpha**2+alpha_derivative),
        }
        for output, increment in expected.items():
            actual = _calculate(database, t, pressure, output) - _calculate(baseline, t, pressure, output)
            np.testing.assert_allclose(actual, increment, rtol=1e-10, atol=1e-10)


def _read_observations(inputs):
    observations = {}
    for name, (kind, pressure, count) in OBSERVATIONS.items():
        record = json.loads((inputs / name).read_bytes())
        t = np.asarray(record["conditions"]["T"], dtype=float)
        values = np.asarray(record["values"], dtype=float)
        if (record["phases"] != [PHASE] or record["components"] not in (["AL"], list(COMPONENTS))
                or record["output"] != kind or record["conditions"]["P"] != pressure
                or t.shape != (count,) or values.shape != (1, count, 1)
                or not np.all(np.isfinite(t) & (t > 0))
                or not np.all(np.isfinite(values) & (values > 0))):
            raise ValueError(f"Unexpected FCC Al comparison data: {name}")
        observations[name] = t, values[0, :, 0]
    return observations


def _write_comparisons(path, observations, database, coefficients):
    low, high = TEMPERATURE_RANGE
    stats = {}
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("dataset", "property", "units", "T_K", "source_P_Pa", "model_reference_P_Pa",
                         "observed", "predicted", "predicted_minus_observed", "status"))
        for name, (t, y) in observations.items():
            kind, pressure, _ = OBSERVATIONS[name]
            covered = (low <= t) & (t < high)
            if kind == "VM":
                unit = "m^3/mol Al"
                predictions = _calculate(database, t[covered], pressure, "VM")
            else:
                unit = "1/K (linear)"
                _, alpha = volume_and_expansivity(t[covered], coefficients)
                predictions = alpha/3
            residuals = predictions - y[covered]
            for temp, obs, pred, residual in zip(t[covered], y[covered], predictions, residuals, strict=True):
                writer.writerow((name, kind, unit, temp, pressure, PRESSURE, obs, pred, residual, "compared"))
            for temp, obs in zip(t[~covered], y[~covered], strict=True):
                writer.writerow((name, kind, unit, temp, pressure, PRESSURE, obs, "", "", "outside review window"))
            stats[name] = {
                "units": unit, "compared": len(residuals), "outside_window": int((~covered).sum()),
                "bias": float(np.mean(residuals)), "rmse": float(np.sqrt(np.mean(residuals**2))),
                "max_abs": float(np.max(np.abs(residuals))),
            }
    return stats


def _digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--datasets", type=Path, required=True, help="Al volume directory in ESPEI-datasets")
    parser.add_argument("--output-dir", type=Path, required=True, help="New detached review directory")
    args = parser.parse_args()

    output = args.output_dir
    inputs = output / "inputs"
    output.mkdir()
    marker = output / ".incomplete"
    marker.touch()
    inputs.mkdir()
    source_hashes = {}
    for name in (MODEL_RECORD, *OBSERVATIONS):
        raw = (args.datasets / name).read_bytes()
        (inputs / name).write_bytes(raw)
        source_hashes[name] = sha256(raw).hexdigest()
    shutil.copyfile(__file__, output / Path(__file__).name)
    coefficients = read_coefficients(inputs / MODEL_RECORD)
    observations = _read_observations(inputs)
    baseline, trial = _unary_database(), _unary_database()
    _add_volume(trial, coefficients)
    for label, database in (("baseline", baseline), ("fcc-al-volume", trial)):
        issues = check_integrity(database)
        if issues:
            raise ValueError(f"{label} integrity errors: {issues}")
        write_database_xml(database, output / f"{label}.xml")
    original = Database(output / "baseline.xml")
    reloaded = Database(output / "fcc-al-volume.xml")
    verify_implementation_roundtrip(baseline, original)
    roundtrip = verify_implementation_roundtrip(trial, reloaded)
    if check_integrity(reloaded):
        raise ValueError("Reloaded FCC Al database failed integrity checks")

    low, high = TEMPERATURE_RANGE
    probe_t = np.unique(np.r_[np.linspace(low, high, 128, endpoint=False), 400., 600., 900., high-0.001,
                              *(t[(low <= t) & (t < high)] for t, _ in observations.values())])
    for database in (trial, reloaded):
        _check_model(database, original, probe_t, coefficients)
    volume, alpha = volume_and_expansivity(probe_t, coefficients)
    np.savetxt(output / "volume-expansivity.csv", np.column_stack((probe_t, volume, alpha)), delimiter=",",
               header="T_K,Vm_m3_per_mol_Al,alpha_vol_per_K", comments="")
    stats = _write_comparisons(output / "observation-comparisons.csv", observations, reloaded, coefficients)
    evidence = {
        "status": "detached_volume_only",
        "endmember": {"phase": PHASE, "constituents": [["AL"], ["VA"]], "site_ratios": [1, 1]},
        "source_sha256": source_hashes,
        "pycalphad_version": pycalphad.__version__,
        "pressure_reference_Pa": PRESSURE,
        "review_temperature_K": {"lower_inclusive": low, "upper_exclusive": high},
        "coefficients_si": coefficients,
        "equations": {
            "VA": "a*T + b*T^2/2 + c*T^3/3 - d/T",
            "VM_m3_per_mol_Al": "V0*exp(VA)",
            "alpha_vol_per_K": "a + b*T + c*T^2 + d/T^2",
            "native_G_contribution_J_per_mol_Al": "(P - 101325)*VM",
        },
        "optimization": "none",
        "xml_roundtrip": roundtrip,
        "numerical_checks": {"temperatures": len(probe_t), "pressures_Pa": [PRESSURE, 100000, 230000],
                             "properties": ["VM", "alpha_vol", "DGM_DP", "GM", "HM", "SM", "CPM"]},
        "observation_metrics": stats,
    }
    (output / "summary.json").write_text(json.dumps(evidence, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for name, digest in source_hashes.items():
        if _digest(args.datasets / name) != digest:
            raise ValueError(f"Source changed during review: {name}")
    files = {p.relative_to(output).as_posix(): _digest(p) for p in sorted(output.rglob("*"))
             if p.is_file() and p != marker}
    (output / "manifest.json").write_text(json.dumps({"files": files}, indent=2) + "\n", encoding="utf-8")
    marker.unlink()


if __name__ == "__main__":
    main()
