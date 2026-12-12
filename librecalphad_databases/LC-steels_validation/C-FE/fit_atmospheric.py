"""Compare two detached atmospheric Fe–C energy fits on identical observations."""

import argparse
from collections import Counter
from importlib.metadata import version
import json
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
from types import SimpleNamespace
import xml.etree.ElementTree as ET

import numpy as np
from pycalphad import Database, Workspace, calculate, variables as v
from scipy.optimize import least_squares

from fit_pressure import (
    ARCHIVE, CEMENTITE, COMPONENTS, GRAPHITE, LIQUID, P_REF, SOLIDS,
    PressureWork,
)
from review_bcc_curvature import digest, snapshot, write_csv, write_json
from review_fe_baseline import bind_export, compare_rows


SEED_HASH = "c6e1eb647b9275b8f73a0d75fcbfaed29adf81cd51671900ea52e07548c99531"
SWARTZ_REVISION = "d1781662db350e7367dfd25651ecff52ab5b7d3e"
SYSTEM = Path("datasets/2-binary/C-Fe")
TREATMENTS = {
    "alpha": (1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 14, 15, 16, 17, 20, 21, 22, 25, 26,
              28, 29, 30, 32, 33, 36, 38, 39, 40, 41),
    "delta": (24, 27, 34),
}
SWARTZ_SOLVUS = SYSTEM / "zpf/C-FE-ZPF-BCC_A2-CEMENTITE_D011-Swartz1969-fig-11-external.json"
ARMS = {"baseline": (), "bcc": ("VBBS",), "bcc-fcc": ("VBBS", "VFCS")}
LABELS = {"baseline": "Pinned baseline", "bcc": "VBBS free", "bcc-fcc": "VBBS and VFCS free"}


def swartz_sources(repo, output):
    from espei.datasets import load_datasets

    def stage(relative):
        data = subprocess.check_output(["git", "-C", str(repo), "show", f"{SWARTZ_REVISION}:{relative}"])
        path = output / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        return path

    groups = {}
    for branch, ids in TREATMENTS.items():
        for number in ids:
            relative = SYSTEM / f"activity/BCC_A2/C-FE-ACR_C-BCC_A2-Swartz1969-{branch}-t{number:02d}.json"
            path = stage(relative)
            doc, = load_datasets([path])
            assert doc["conditions"]["P"] == P_REF and doc["output"] == "ACR_C"
            assert doc["phases"] == ["BCC_A2"] and doc["bibtex"] == "Swartz1969"
            groups[str(relative)] = f"Swartz {branch} {number}"
    solvus, = load_datasets([stage(SWARTZ_SOLVUS)])
    stage("source-data/Swartz1969-carbon-solubility.md")
    return groups, solvus


def swartz_activity(database, groups, data):
    from fit import activity_rows
    import fit

    entries = [{"role": "activity", "group": group, "path": name, "sha256": digest(data / name)}
               for name, group in groups.items()]
    # Temporarily reuse the archived loader and unary graphite reference adapter
    # with the separate, staged source allowlist.
    original = fit.DATA
    try:
        fit.DATA = data
        rows = activity_rows(database, entries)
    finally:
        fit.DATA = original
    assert sum("alpha" in row["group"] for row in rows) == 89 and len(rows) == 98
    assert np.all(np.isfinite([row["target"] for row in rows]))
    return rows


def bind_pressure(trial, ambient, database, volumes, params):
    from fit import zpf_inputs

    bind_export(trial, ambient, params)
    objective = trial.objective
    entries = [entry for group in objective.zpf.values() for entry, _, _ in group]
    objective.zpf = zpf_inputs(database, entries, params)
    objective.verify_native_hyperplanes(params)
    PressureWork(database, volumes).bind(objective)


def export_slopes(seed, output, coefficients):
    from lxml import etree
    from pycalphad_xml.parser import this_dir
    from librecalphad_databases.validation import check_integrity

    root = ET.parse(seed)
    previous = {}
    for name, value in coefficients.items():
        node = root.find(f"Expr[@id='{name}']")
        previous[name] = node.text
        node.text = repr(float(value))
    root.write(output, encoding="utf-8", xml_declaration=True)
    etree.RelaxNG(etree.parse(this_dir / "database.rng")).assertValid(etree.parse(output))
    reloaded = ET.parse(output)
    for name, value in previous.items():
        reloaded.find(f"Expr[@id='{name}']").text = value
    assert ET.canonicalize(ET.tostring(reloaded.getroot(), encoding="unicode")) == ET.canonicalize(
        ET.tostring(ET.parse(seed).getroot(), encoding="unicode")
    )
    database = Database(output)
    assert check_integrity(database) == [
        "('LIQUID', (('C', 'FE'), ('VA', 'VA')), 'MQMX', None, ''): 2 duplicate parameter records"
    ]
    return database


def verify_properties(seed, database, shifts):
    """Check analytic affine shifts at fixed site fractions after XML reload."""
    rows = []
    for phase, x, points, pivot, name in (
        (SOLIDS[0], 0., None, 1050, "VBBS"),
        (SOLIDS[0], .001, [[1., .001 / (3*(1-.001)), 1-.001 / (3*(1-.001))]], 1050, "VBBS"),
        (SOLIDS[1], 0., None, 1250, "VFCS"),
        (SOLIDS[1], .02, [[1., .02 / (1-.02), 1-.02 / (1-.02)]], 1250, "VFCS"),
        (LIQUID, 0., None, 0, ""), (CEMENTITE, .25, None, 0, ""), (GRAPHITE, 1., None, 0, ""),
    ):
        comps = COMPONENTS if points or phase == CEMENTITE else ["C" if phase == GRAPHITE else "FE", "VA"]
        t = np.array([400., 489.99, 490., 490.01, 800., 1050., 1250., 1700., 1800.])
        t = np.r_[199.99, 200., 200.01, t] if phase != CEMENTITE else t
        # At a fixed bulk composition the liquid is frozen here at pure Fe;
        # binary liquid is checked separately through its relaxed G and μ.
        slope = x * shifts.get(name, 0.)
        offset = x * shifts.get("VBBH", 0.) if phase == SOLIDS[0] else 0.
        expected = {"GM": offset+slope*(t-pivot), "HM": (offset-slope*pivot)*np.ones_like(t),
                    "SM": -slope*np.ones_like(t), "CPM": np.zeros_like(t)}
        for prop, change in expected.items():
            before, after = [calculate(db, comps, phase, T=t, P=[P_REF, 1e6], output=prop,
                                       points=points)[prop].values.squeeze() for db in (seed, database)]
            delta = after - before
            want = np.broadcast_to(change, delta.shape)
            np.testing.assert_allclose(delta, want, rtol=0, atol=2e-8)
            rows.append({"phase": phase, "x_C": x, "property": prop,
                         "max_abs_shift_error": float(np.max(abs(delta-want)))})
    return rows


def add_swartz_results(objective, rows, params, database):
    model = objective.model
    t, x, target = (np.array([r[key] for r in rows]) for key in ("T", "x", "target"))
    errors = model.evaluate("BCC_A2", t, x, params)[:, 1] - target
    native = np.array([Workspace(database, COMPONENTS, ["BCC_A2"],
                                {v.T: temp, v.P: P_REF, v.N: 1, v.X("C"): carbon}).get(v.MU("C"))
                       for temp, carbon in zip(t, x, strict=True)])
    np.testing.assert_allclose(native-target, errors, rtol=0, atol=1e-3)
    return errors


def atmospheric_residuals(trial, included, activity):
    """The reported inherited rows and three equally weighted Swartz δ treatments."""
    model = trial.objective.model
    t, x, target = (np.array([r[k] for r in activity]) for k in ("T", "x", "target"))
    groups = [np.array([r["group"] == f"Swartz delta {n}" for r in activity]) for n in TREATMENTS["delta"]]
    from fit import ACTIVITY_SIGMA

    scale = ACTIVITY_SIGMA * np.sqrt(len(groups))

    def residuals(free):
        historical = trial.residuals(free)
        raw = model.evaluate("BCC_A2", t, x, trial.full(free))[:, 1] - target
        return np.r_[historical[included], [np.mean(raw[group])/scale for group in groups]]

    return residuals


def solve_arms(trial, start, included, activity, *, arms=ARMS, row_multipliers=None):
    refit = trial.refit
    residuals = atmospheric_residuals(trial, included, activity)
    vectors, results = {}, {}
    for key, names in arms.items():
        indices = [list(np.array(refit.NAMES)[refit.FREE]).index(name) for name in names]
        if not names:
            vectors[key] = start
            results[key] = {"status": "not_optimized"}
            continue

        multiplier = 1. if row_multipliers is None else row_multipliers[key]

        def active_residuals(active):
            full = start.copy()
            full[indices] = active
            return residuals(full) * multiplier

        problem = SimpleNamespace(residuals=active_residuals)
        jac = lambda active: refit.finite_difference(problem, active)
        initial_jac = jac(start[indices])
        fit = least_squares(active_residuals, start[indices], jac=jac, **refit.SETTINGS)
        vectors[key] = start.copy()
        vectors[key][indices] = fit.x
        results[key] = {
            "free": names, "success": bool(fit.success), "status": int(fit.status), "message": fit.message,
            "evaluations": fit.nfev, "jacobian_evaluations": fit.njev, "optimality": float(fit.optimality),
            "initial_jacobian": initial_jac.tolist(), "final_jacobian": fit.jac.tolist(),
            "initial_singular_values": np.linalg.svd(initial_jac, compute_uv=False).tolist(),
            "final_singular_values": np.linalg.svd(fit.jac, compute_uv=False).tolist(),
        }
    for key, free in vectors.items():
        residual = residuals(free)
        results[key].update(Q=float(residual @ residual), Q_parent=float(residual[:-3] @ residual[:-3]),
                             Q_delta=float(residual[-3:] @ residual[-3:]), delta_terms=residual[-3:].tolist(),
                             coefficients=refit.coefficients(trial.full(free)))
        if row_multipliers is not None:
            weighted = residual * row_multipliers[key]
            results[key]["Q_optimized"] = float(weighted @ weighted)
        print(key, results[key]["Q"], results[key]["Q_delta"], flush=True)
    return vectors, results


def stage_trial(seed, datasets, output, scripts):
    if digest(seed / "manifest.json") != SEED_HASH:
        raise ValueError("Expected the pinned joint-011-pressure manifest")
    if output.is_relative_to(seed) or output.is_relative_to(datasets):
        raise ValueError("Place the derivative outside the input directories")
    output.mkdir()
    marker = output / ".incomplete"
    marker.touch()
    inputs = output / "inputs"
    saved = inputs / "joint-011-pressure"
    snapshot(seed, saved)
    assert digest(saved / "manifest.json") == SEED_HASH
    for name in ("fit_atmospheric.py", "report_atmospheric.py", "fit_pressure.py",
                 "review_bcc_curvature.py", "review_fe_baseline.py", *scripts):
        copyfile(Path(__file__).with_name(name), inputs / name)
    return saved, marker


def prepare_trial(saved):
    parent = saved / "inputs/joint-009-fe-baseline"
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(parent / ARCHIVE))
    from evaluate_mqm import engines
    from fit_delta import Trial, verify_parent, vector
    from fit_mqm import csv_rows

    verify_parent()
    _, assess, review = engines()
    trial = Trial()
    pressure = json.loads((saved / "results.json").read_text())
    start = vector(trial, {"coefficients": pressure["replay_coefficients"]})
    params = trial.full(start)
    xml = saved / "Fe-C.xml"
    baseline = Database(xml)
    ambient = Database(parent / "Fe-C.xml")
    bind_pressure(trial, ambient, baseline, pressure["volumes_V0_VA"], params)
    terms = csv_rows(saved / "objective-terms.csv")
    historic = trial.residuals(start)
    np.testing.assert_allclose(historic, [float(r["pressure_residual"]) for r in terms], rtol=0, atol=1e-8)
    included = np.array([r["scored_reported_only"] == "True" for r in terms])
    assert len(terms) == 603 and included.sum() == 587
    descriptors = csv_rows(saved / "retained-rows.csv") + csv_rows(parent / "training-composition.csv")
    compare_rows(
        [{"file": r["file"], "source_row": r["row"], "phase": r["phase"],
          "T_K": float(r["T"]), "P_Pa": float(r["P"]),
          "weight_denominator": float(r.get("sigma", r.get("sigma_effective")))}
         for r in descriptors],
        terms, ("file", "source_row", "phase", "T_K", "P_Pa", "weight_denominator"),
    )
    assert Counter(r["source"] for r, keep in zip(descriptors, included, strict=True)
                   if keep and float(r["P"]) != P_REF) == {"FCC Scheil 1961": 46, "Liquid Ueda Fe activity": 21}
    return trial, start, baseline, terms, descriptors, included, assess, review


def run(seed, datasets, output):
    from report_atmospheric import render_report, review_fit

    saved, marker = stage_trial(seed, datasets, output, ())
    additions = saved.parent / "ESPEI-datasets"
    groups, solvus = swartz_sources(datasets, additions)
    trial, start, baseline, terms, descriptors, included, assess, review = prepare_trial(saved)
    parent = saved / "inputs/joint-009-fe-baseline"
    xml = saved / "Fe-C.xml"
    activity = swartz_activity(baseline, groups, additions)
    vectors, results = solve_arms(trial, start, included, activity)
    write_json(output / "optimization.json", {
        "settings": trial.refit.SETTINGS, "central_difference_step": 2e-4,
        "parameter_scales": trial.refit.coefficients(trial.refit.SCALE),
        "swartz_revision": SWARTZ_REVISION, "versions": {name: version(name) for name in
            ("pycalphad", "pycalphad-xml", "espei", "numpy", "scipy")},
        "results": results,
    })
    if any(not result.get("success", True) for result in results.values()):
        raise RuntimeError("A deterministic arm failed; see optimization.json")
    databases = {"baseline": baseline}
    for key, names in ARMS.items():
        if not names:
            continue
        changes = {name: results[key]["coefficients"][name] for name in names}
        databases[key] = db = export_slopes(xml, output / f"Fe-C-{key}.xml", changes)
        shifts = {n: val - float(baseline.symbols[n]) for n, val in changes.items()}
        write_csv(output / f"properties-{key}.csv", verify_properties(baseline, db, shifts))
    evidence = review_fit(
        output, saved, parent, trial, databases, vectors, results, terms, descriptors,
        assess, review, activity, solvus,
    )
    write_json(output / "review.json", evidence)
    render_report(output, saved, results, evidence["source_scores"], evidence["endpoint_checks"],
                  evidence["peritectic_comparisons"])
    write_json(output / "manifest.json", {
        "completion_status": "complete", "installed": False, "pressure_Pa": P_REF,
        "parent_manifest_sha256": SEED_HASH, "dataset_revision": SWARTZ_REVISION,
        "files": {p.relative_to(output).as_posix(): {"sha256": digest(p)}
                  for p in sorted(output.rglob("*")) if p.is_file() and p != marker},
    })
    marker.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", required=True, type=Path, help="Completed pinned joint-011-pressure bundle")
    parser.add_argument("--datasets", required=True, type=Path, help="ESPEI-datasets Git checkout")
    parser.add_argument("--output", required=True, type=Path, help="New detached output directory")
    args = parser.parse_args()
    run(args.seed.resolve(), args.datasets.resolve(), args.output.resolve())
