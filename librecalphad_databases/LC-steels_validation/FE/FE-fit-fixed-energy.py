"""Review detached unary Fe Gibbs offsets with the Desai Cp shapes frozen."""

import argparse
import csv
from importlib.metadata import version
from importlib.util import module_from_spec, spec_from_file_location
import json
import math
from pathlib import Path
from shutil import copyfile
import sys

import numpy as np
from pycalphad import Database

from fixed_energy_report import write_report


def load_joint_driver():
    path = Path(__file__).with_name("FE-fit-joint-vacancies.py")
    spec = spec_from_file_location("fe_joint_vacancies", path)
    module = module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


joint = load_joint_driver()
NAMES = joint.MELT_NAMES[2:]
SCALES = joint.MELT_SCALES[2:]
LIMITS = joint.MELT_LIMITS[2:]
MAIN = "braun-holdout-evaluated"


def verify_parent(path):
    if (path / ".incomplete").exists():
        raise ValueError("The Desai parent is incomplete")
    manifest = json.loads((path / "manifest.json").read_text())
    for name, expected in manifest.items():
        entry = Path(name)
        if entry.is_absolute() or ".." in entry.parts or joint.digest(path / entry) != expected:
            raise ValueError(f"Invalid parent manifest entry: {name}")
    return manifest


def parent_vector(case):
    coefficients = case["coefficients"]
    if coefficients.keys() != set(joint.MELT_NAMES):
        raise ValueError("Unexpected Desai parent coefficients")
    return np.array([coefficients[name] for name in joint.MELT_NAMES]) / joint.MELT_SCALES


def freeze_shape(base, response, slopes):
    """Absorb the two Cp responses, leaving just the three relative energy columns."""
    return base + response[:, :2] @ slopes, response[:, 2:]


def phase_parity(rows, cutoffs, parent, analytic_parent, analytic, reloaded, defects):
    """Check absolute G/H/S/Cp and isolate the affine, full-occupancy response."""
    probes = {298., joint.TREF, 1811., *cutoffs.values()}
    grid = sorted(set(np.linspace(298., 1900., 65))
                  | {row.temperature_K for row in rows}
                  | {row.reference_temperature_K for row in rows if row.reference_temperature_K is not None}
                  | {p for t in probes for p in (math.nextafter(t, -math.inf), t, math.nextafter(t, math.inf))})
    expected_max = np.array([1e-5, 1e-5, 1e-8, 1e-8])
    errors = {}
    for phase in joint.PHASES:
        baseline = np.array([analytic_parent(phase, t)[0] for t in grid])
        parent_xml = np.array([parent[phase](t) for t in grid])
        fit = np.array([analytic(phase, t)[0] for t in grid])
        export = np.array([reloaded(phase, t)[0] for t in grid])
        parent_error = np.max(abs(baseline - parent_xml), axis=0)
        xml_error = np.max(abs(fit - export), axis=0)
        assert np.all(parent_error < expected_max) and np.all(xml_error < expected_max)
        if not defects:
            delta = fit - baseline
            h, s = delta[0, 1:3]
            np.testing.assert_allclose(delta[:, 0], h - np.array(grid) * s, atol=1e-6, rtol=0.)
            np.testing.assert_allclose(delta[:, 1], h, atol=1e-6, rtol=0.)
            np.testing.assert_allclose(delta[:, 2], s, atol=1e-8, rtol=0.)
            np.testing.assert_allclose(delta[:, 3], 0., atol=1e-8, rtol=0.)
            if phase == joint.BCC:
                np.testing.assert_array_equal(fit, baseline)
        if phase in defects:
            xml_error = [*xml_error[:3], None]
        errors[phase] = {"parent_XML_max_abs_G_H_S_Cp": parent_error.tolist(),
                         "fit_XML_max_abs_G_H_S_Cp": list(xml_error),
                         "max_abs_Cp_change_from_parent": float(np.max(abs(fit[:, 3] - baseline[:, 3])))}
    return {"min_T_K": grid[0], "max_T_K": grid[-1], "probes_per_phase": len(grid), "phases": errors}


def run(parent, output):
    manifest = verify_parent(parent)
    data = json.loads((parent / "results.json").read_text())
    folds = {
        fold: data["folds"][selection["base_fold"]]
        for fold, selection in data["transition_selections"].items() if selection["selection"] == "evaluated"
    }
    if len(folds) != 6 or MAIN not in folds:
        raise ValueError("Expected six matched Desai evaluated folds")
    lookup = {(case["fold"], case["name"]): case for case in data["cases"]}
    parent_scores = {}
    with (parent / "residuals.csv").open() as stream:
        for row in csv.DictReader(stream):
            if row["fold"] in folds and row["case"] == "melt-vacancy-free":
                parent_scores.setdefault(row["fold"], []).append(row)

    output.mkdir()
    marker = output / ".incomplete"
    marker.touch()
    inputs = output / "inputs"
    inputs.mkdir()
    for name in ("FE-fit-fixed-energy.py", "fixed_energy_report.py", "FE-fit-joint-vacancies.py",
                 "joint_vacancy_report.py", "joint-vacancy-model-selection.md"):
        copyfile(Path(__file__).with_name(name), inputs / name)
    parent_snapshot = inputs / "desai-parent"
    for name, expected in (manifest | {"manifest.json": joint.digest(parent / "manifest.json")}).items():
        destination = parent_snapshot / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        copyfile(parent / name, destination)
        if joint.digest(destination) != expected:
            raise ValueError(f"Parent changed while copying {name}")

    files = joint.InputRecords(parent_snapshot / "inputs/datasets", inputs / "datasets")
    seed_path = parent_snapshot / "inputs/seed.xml"
    seed = Database(str(seed_path))
    if joint.digest(seed_path) != data["seed_sha256"]:
        raise ValueError("Wrong Desai seed")
    rows, target = joint.observations(files, include_morris=True)
    rows.extend(joint.vollmer_comparisons(files))
    rows.extend(joint.series(files, "FE-HM-LIQUID-Schaefers1994.json", joint.SCHAEFERS_SOURCE,
                             "liquid", "HM", joint.LIQUID, scale=500, role=joint.SCHAEFERS_DROP))
    rows.extend(joint.ferrier_observations(files))
    transition_rows = joint.desai_observations(files)
    rows.extend(transition_rows)
    target[1] = transition_rows[0].temperature_K
    expressions = {phase: joint.occupied_expression(seed, phase) for phase in joint.PHASES}
    cutoffs = {}
    for phase, attribute in ((joint.BCC, "TC"), (joint.FCC, "NT")):
        model = joint.Model(seed, joint.COMPONENTS, phase)
        cutoffs[phase] = float(getattr(model, attribute).xreplace(dict.fromkeys(model.site_fractions, 1.)))
    _, _, _, _, benchmarks, _ = joint.load_defect_controls(
        files, parent_snapshot / "inputs/control", seed_path, expressions, cutoffs[joint.BCC],
    )
    for filename in data["source_files"]:
        if filename.startswith(("FE-TRANSFORMATION_", "FE-MELTING_", "FE-PULSE_")):
            benchmarks[filename] = files.read(filename, disabled=True)
    assert files.files == data["source_files"]

    pressures = {}
    for row in rows:
        pressures.setdefault(row.pressure_Pa or joint.P, set()).update(node for node, _ in row.terms())
    occupied = {p: joint.native_nodes(seed, expressions, nodes, pressure=p) for p, nodes in pressures.items()}
    base = np.array([sum(sign * occupied[row.pressure_Pa or joint.P][node] for node, sign in row.terms())
                     for row in rows])
    response = np.array([sum(sign * joint.host_response(*node) for node, sign in row.terms()) for row in rows])
    observed = np.array([row.observed for row in rows])
    melt_t = target[-1]
    gap = occupied[joint.P][joint.BCC, melt_t, "GM"] - occupied[joint.P][joint.LIQUID, melt_t, "GM"]
    cases, scores, curves, reloaded_curves, exports = {}, [], {}, {}, {}

    for fold, scope in folds.items():
        folder = output / fold
        folder.mkdir()
        prior = lookup[fold, "melt-vacancy-free"]
        assert not prior["defects"] and prior["liquid_offset"]["H_fitted"]
        start = parent_vector(prior)
        native_parent = Database(str(parent_snapshot / fold / "melt-vacancy-free.xml"))
        parent_functions = {phase: joint.fixed_model(native_parent, phase) for phase in joint.PHASES}
        defects = {phase: joint.Vacancy(**model) for phase, model in lookup[fold, "melt-central"]["defects"].items()}
        training = np.array([joint.joint_training(row, scope["hot_cp_training_source"], scope["train_morris"],
                                                   scope["train_ferrier"], "evaluated") for row in rows])
        weights = joint.scales_for(rows, training)

        def prepare(active_defects):
            vacancy = joint.vacancy_thermo(active_defects)
            delta_g = vacancy[joint.BCC](melt_t)[1][0] if vacancy else 0.
            melt = joint.MeltConstraint(melt_t, gap + delta_g)
            increment, matrix = melt.increments(rows, response)
            correction = joint.correction_vector(vacancy, rows) + increment
            reduced_base, jacobian = freeze_shape(base, matrix, start[:2])
            assert np.all(jacobian[[row.property == "CPM" for row in rows]] == 0.)
            return melt, matrix, correction, reduced_base, jacobian

        def record(name, energy, active_defects, inputs, optimizer, *, export=False):
            melt, matrix, correction, _, _ = inputs
            values = np.concatenate((start[:2], energy))
            h, s = melt.offsets(values)
            offset = h - joint.v.T * s
            host = joint.corrected_host(expressions, values[:-1], offset)
            evaluate = joint.phases_thermo(host, active_defects)
            case, residuals = joint.review_case(
                name, fold, rows, evaluate, target, values, active_defects, optimizer,
                base, matrix, correction, weights, training, melt=melt,
            )
            case["liquid_offset"] = {"delta_H_J_mol": h, "derived_delta_S_J_mol_K": s}
            case["alpha_ref_G_H_S_Cp"] = evaluate(joint.BCC, joint.TREF)[0].tolist()
            cases[fold, name], curves[fold, name] = case, evaluate
            scores.extend(residuals)
            if export:
                path = folder / f"{name}.xml"
                reloaded, checks = joint.export_checked(seed, host, active_defects, cutoffs, evaluate,
                                                        case["transitions"], path, liquid_offset=offset)
                checks["frozen_shape_parity"] = phase_parity(
                    rows, cutoffs, parent_functions, curves[fold, "desai-parent"], evaluate, reloaded, active_defects,
                )
                xml_errors = [sum(sign * reloaded(phase, t)[0][joint.PROPS.index(prop)]
                                  for (phase, t, prop), sign in row.terms()) - residual["prediction"]
                              for row, residual in zip(rows, residuals, strict=True)
                              if not (active_defects and row.property == "CPM" and row.final in active_defects)]
                np.testing.assert_allclose(xml_errors, 0., atol=1e-5, rtol=0.)
                checks["max_abs_XML_observation_error"] = max(map(abs, xml_errors))
                exports[f"{fold}/{path.name}"] = checks
                reloaded_curves[fold, name] = reloaded
            return case, residuals

        fixed = prepare({})
        parent_case, replayed = record("desai-parent", start[2:], {}, fixed, {"status": "not_optimized"})
        historical = parent_scores[fold]
        for old, new in zip(historical, replayed, strict=True):
            assert (old["file"], int(old["index"]), old["training"]) == (new["file"], new["index"], str(new["training"]))
            np.testing.assert_allclose([float(old[k]) for k in ("observed", "prediction", "sigma_effective")],
                                       [new[k] for k in ("observed", "prediction", "sigma_effective")],
                                       atol=1e-8, rtol=0.)
        np.testing.assert_allclose(parent_case["Q"], prior["Q"], atol=1e-10, rtol=0.)

        def fit(prepared):
            _, _, correction, frozen_base, matrix = prepared
            return joint.fit_parameters(frozen_base, matrix, correction, observed, weights, training,
                                        start[2:], names=NAMES, limits=LIMITS)

        fitted, optimizer = fit(fixed)
        direct, _ = record("fixed-shape-trf", fitted, {}, fixed, optimizer, export=True)
        np.testing.assert_allclose(direct["Q"], parent_case["Q"], atol=1e-9, rtol=0.)
        _, _, correction, frozen_base, matrix = fixed
        residual_start = frozen_base + correction - observed
        anchors = training & np.array([row.property == "GM" for row in rows])
        exact = fitted.copy()
        exact[:2] = np.linalg.solve(matrix[anchors, :2], -residual_start[anchors])
        assert np.all(abs(exact) <= LIMITS)
        record("exact-solid-anchors", exact, {}, fixed, {"status": "derived_from_two_equalities"})

        vacancy = prepare(defects)
        record("vacancies-added", fitted, defects, vacancy, {"status": "not_optimized"})
        parameters, optimizer = fit(vacancy)
        record("vacancies-trf", parameters, defects, vacancy, optimizer, export=True)
        if fold == MAIN:
            draw, evidence = joint.sample(seed, fitted, matrix[training] / weights[training, None],
                                          (residual_start / weights)[training], folder / "fixed-shape-espei",
                                          names=NAMES, limits=LIMITS)
            record("fixed-shape-espei", draw, {}, fixed, evidence, export=True)

    joint.write_csv(output / "residuals.csv", scores)
    results = {
        "cases": list(cases.values()), "folds": folds, "main_fold": MAIN, "cutoffs_K": cutoffs,
        "pressure_Pa": joint.P, "parent_manifest_sha256": joint.digest(parent_snapshot / "manifest.json"),
        "source_files": files.files, "XML_checks": exports,
        "energy_scales": dict(zip(NAMES, SCALES, strict=True)),
        "scaled_bounds_abs": dict(zip(NAMES, LIMITS, strict=True)),
        "software": {package: version(package) for package in data["software"]},
    }
    joint.write_json(output / "results.json", results)
    write_report(output, expressions, results, cases, scores, curves, reloaded_curves, benchmarks)
    files_out = sorted(path for path in output.rglob("*") if path.is_file() and path != marker)
    joint.write_json(output / "manifest.json", {path.relative_to(output).as_posix(): joint.digest(path)
                                                for path in files_out})
    marker.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent", required=True, type=Path, help="Complete Desai evaluated review bundle")
    parser.add_argument("--output", required=True, type=Path, help="New review directory")
    args = parser.parse_args()
    run(args.parent, args.output)
