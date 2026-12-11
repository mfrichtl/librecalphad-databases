"""Compare matched atmospheric Fe–C fits over four Lobo–Geiger weights."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from multiprocessing import get_context
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
from pycalphad import Database

from fit_atmospheric import (
    SEED_HASH, SWARTZ_REVISION, SYSTEM, export_slopes, prepare_trial, solve_arms,
    stage_trial, swartz_activity, swartz_sources, verify_properties,
)
from fit_pressure import CEMENTITE, GRAPHITE, P_REF, SOLIDS
from report_atmospheric import review_fit
from report_lobo_weights import plot_solvi, render_report, solvus_evidence
from review_bcc_curvature import digest, map_curves, write_csv, write_json


LOBO = "BCC Lobo–Geiger"
COMPARISON_REVISION = "1a1ed6005288d3ce36bd22b6164f87a431045041"
WEIGHTS = {"full": 1., "half": .5, "quarter": .25, "zero": 0.}
RELEASES = {"offset": ("VBBH",), "offset-slope": ("VBBH", "VBBS")}
ARMS = {"baseline": (), **{f"{release}-{weight}": names
                          for release, names in RELEASES.items() for weight in WEIGHTS}}
LABELS = {"baseline": "Pinned baseline", **{
    f"{release}-{weight}": f"{' + '.join(names)} · {factor:g}×"
    for release, names in RELEASES.items() for weight, factor in WEIGHTS.items()
}}
STYLES = dict(zip(ARMS, (":", "-", "--", "-.", (0, (1, 1, 4, 1)),
                         (0, (7, 3)), (0, (5, 2, 1, 2, 1, 2)),
                         (0, (3, 1, 1, 1)), (0, (1, 2))), strict=True))
BCC, FCC = SOLIDS
COMPARISONS = {
    ("Hasebe", "Hasebe1985-table-I", GRAPHITE): (GRAPHITE, 4, "Fit source"),
    ("Lobo–Geiger", "Lobo1976-table-I", GRAPHITE): (GRAPHITE, 2, "Gas-imposed comparison"),
    ("Smith", "Smith1962-fig-6", GRAPHITE): (GRAPHITE, 1, "Gas-derived holdout"),
    ("Hasebe", "Hasebe1985-table-I", CEMENTITE): (CEMENTITE, 7, "Fit source"),
    ("Hasebe", "Hasebe1985-table-II", FCC): (FCC, 5, "Fit source"),
}


def comparison_rows(repo, destination):
    from espei.datasets import load_datasets

    rows = []
    for (source, suffix, phase), (partner, count, role) in COMPARISONS.items():
        zpf_phase = "GRAPHITE" if phase == GRAPHITE else phase
        relative = SYSTEM / "zpf" / f"C-FE-ZPF-{BCC}-{zpf_phase}-{suffix}.json"
        path = destination / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(subprocess.check_output(
            ["git", "-C", str(repo), "show", f"{COMPARISON_REVISION}:{relative}"]
        ))
        doc, = load_datasets([path], include_disabled=True)
        pressure = doc["conditions"]["P"]
        assert pressure == (-1 if source == "Smith" else P_REF)
        assert bool(doc.get("disabled", False)) == (source == "Smith")
        assert doc["output"] == "ZPF" and len(doc["values"]) == count
        for index, (temp, tie) in enumerate(zip(doc["conditions"]["T"], doc["values"], strict=True), 1):
            assert {phase for phase, _, _ in tie} == {BCC, zpf_phase}
            for phase, _, (carbon,) in tie:
                if carbon is not None:
                    rows.append({"source": source, "partner": partner, "role": role, "file": str(relative),
                                 "source_row": index, "phase": phase, "T_K": temp,
                                 "P_source_Pa": None if pressure == -1 else pressure,
                                 "P_prediction_Pa": P_REF, "x_observed": carbon})
    return rows


def row_weights(descriptors, included):
    mask = np.array([row.get("source") == LOBO for row, keep
                     in zip(descriptors, included, strict=True) if keep] + [False]*3)
    assert mask.sum() == 29
    factors = {"baseline": 1., **{f"{release}-{weight}": factor
                                 for release in RELEASES for weight, factor in WEIGHTS.items()}}
    return factors, {key: np.where(mask, np.sqrt(factor), 1.) for key, factor in factors.items()}


def map_export(path, diagrams_dir, phases):
    # This worker uses only a reloaded XML and the archived diagram phase styles.
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(diagrams_dir))
    return map_curves(SimpleNamespace(P=P_REF), Database(path), phases)


def run(seed, datasets, output, workers):
    saved, marker = stage_trial(seed, datasets, output, ("fit_lobo_weights.py", "report_lobo_weights.py"))
    additions = saved.parent / "ESPEI-datasets"
    groups, solvus = swartz_sources(datasets, additions)
    observations = comparison_rows(datasets, additions)
    trial, start, baseline, terms, descriptors, included, assess, review = prepare_trial(saved)
    parent = saved / "inputs/joint-009-fe-baseline"
    activity = swartz_activity(baseline, groups, additions)
    factors, multipliers = row_weights(descriptors, included)
    vectors, results = solve_arms(trial, start, included, activity, arms=ARMS,
                                  row_multipliers=multipliers)
    for key, result in results.items():
        result["lobo_weight"] = factors[key]
    refit = trial.refit
    write_json(output / "optimization.json", {
        "settings": refit.SETTINGS, "central_difference_step": 2e-4,
        "parameter_scales": refit.coefficients(refit.SCALE), "start": refit.coefficients(trial.full(start)),
        "swartz_revision": SWARTZ_REVISION, "comparison_revision": COMPARISON_REVISION,
        "versions": {name: version(name) for name in ("pycalphad", "pycalphad-xml", "espei", "numpy", "scipy")},
        "results": results,
    })
    if any(not result.get("success", True) for result in results.values()):
        raise RuntimeError("A deterministic arm failed; see optimization.json")

    xml = saved / "Fe-C.xml"
    databases, paths = {"baseline": baseline}, {"baseline": xml}
    for key, names in ARMS.items():
        if names:
            paths[key] = output / f"Fe-C-{key}.xml"
            changes = {name: results[key]["coefficients"][name] for name in names}
            databases[key] = export_slopes(xml, paths[key], changes)
            shifts = {name: value-float(baseline.symbols[name]) for name, value in changes.items()}
            write_csv(output / f"properties-{key}.csv", verify_properties(baseline, databases[key], shifts))

    with ProcessPoolExecutor(workers, mp_context=get_context("spawn")) as pool:
        mapped = {(key, scope): pool.submit(map_export, path, refit.PARENT, phases)
                  for key, path in paths.items() for scope, phases in assess.SCOPES.items()}
        import review_delta

        markers = []
        for name, marker_style in (("Smith", ("D", "#7c4511")), ("Lobo–Geiger", ("^", "#863868")),
                                   ("Hasebe", ("o", "#224b72"))):
            review_delta.MARKERS[name] = (*marker_style, name)
        for row in observations:
            markers.append((row["x_observed"], row["T_K"], [BCC, row["partner"]], row["source"]))
        evidence = review_fit(
            output, saved, parent, trial, databases, vectors, results, terms, descriptors, assess,
            review, activity, solvus, labels=LABELS, styles=STYLES, mapped=mapped,
            additional_markers=markers,
        )
        endpoints, curves = solvus_evidence(observations, trial, databases, vectors, results)

    write_json(output / "review.json", evidence)
    write_csv(output / "ferrite-endpoints.csv", endpoints)
    write_csv(output / "ferrite-curves.csv", curves)
    plot_solvi(output, endpoints, curves, LABELS, STYLES, RELEASES, WEIGHTS)
    render_report(output, saved, results, evidence["source_scores"], evidence["endpoint_checks"],
                  evidence["peritectic_comparisons"], endpoints, LABELS)
    write_json(output / "manifest.json", {
        "completion_status": "complete", "installed": False, "pressure_Pa": P_REF,
        "parent_manifest_sha256": SEED_HASH, "swartz_revision": SWARTZ_REVISION,
        "comparison_revision": COMPARISON_REVISION,
        "files": {p.relative_to(output).as_posix(): {"sha256": digest(p)}
                  for p in sorted(output.rglob("*")) if p.is_file() and p != marker},
    })
    marker.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", required=True, type=Path, help="Completed pinned joint-011-pressure bundle")
    parser.add_argument("--datasets", required=True, type=Path, help="ESPEI-datasets Git checkout")
    parser.add_argument("--output", required=True, type=Path, help="New detached output directory")
    parser.add_argument("--workers", type=int, default=4, help="Independent XML phase-map workers")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    run(args.seed.resolve(), args.datasets.resolve(), args.output.resolve(), args.workers)
