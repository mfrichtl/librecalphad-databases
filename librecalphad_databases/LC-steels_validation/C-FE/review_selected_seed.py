"""Regenerate atmospheric diagrams for the selected joint-013 Fe–C export."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
import json
from multiprocessing import get_context
from pathlib import Path
from shutil import copyfile
import xml.etree.ElementTree as ET

import numpy as np
from pycalphad import Database

from fit_atmospheric import (
    SEED_HASH, SWARTZ_REVISION, prepare_trial, stage_trial, swartz_activity, swartz_sources,
    verify_properties,
)
from fit_lobo_weights import COMPARISON_REVISION, comparison_rows, map_export
from fit_pressure import LIQUID, P_REF, SOLIDS
from report_atmospheric import review_fit
from report_selected_seed import render_report
from review_bcc_curvature import digest, write_csv, write_json
from review_ferrite_benchmark import check_peritectic, gustafson_map
from review_ferrite_sources import (
    GUSTAFSON_HASH, MARKERS, NEW_SOURCES, review_new_activity, review_solvi, source_records,
)


SELECTED_MANIFEST_HASH = "3acbffd523cfc89f34147b868e88c75d3788abfde74ce0ce23df9433bd948fcf"
SELECTED_XML = "Fe-C-offset-slope-full.xml"
SELECTED_XML_HASH = "aa1b5c3aad1fd1baf636628a679ac59343f37c020b270db09f6d7870ef01357c"
LABELS = {"baseline": "Joint-011 control", "selected": "Joint-013 selected", "gustafson": "Gustafson (1985)"}
STYLES = {"baseline": ":", "selected": "-", "gustafson": "--"}


def verify_selected(source):
    manifest = source / "manifest.json"
    if (source / ".incomplete").exists() or digest(manifest) != SELECTED_MANIFEST_HASH:
        raise ValueError("Expected the completed joint-013 Lobo sweep")
    files = json.loads(manifest.read_text())["files"]
    for name, record in files.items():
        if digest(source / name) != record["sha256"]:
            raise ValueError(f"Wrong joint-013 source hash: {name}")
    if files[SELECTED_XML]["sha256"] != SELECTED_XML_HASH:
        raise ValueError("Unexpected selected XML hash")
    return files


def verify_affine_change(control, selected):
    before, after = (ET.parse(path).getroot() for path in (control, selected))
    for name in ("VBBH", "VBBS"):
        selector = f"Expr[@id='{name}']"
        after.find(selector).text = before.find(selector).text
    if ET.canonicalize(ET.tostring(before)) != ET.canonicalize(ET.tostring(after)):
        raise ValueError("The selected XML differs outside VBBH and VBBS")


def phase_markers(trial, observations, review_delta):
    from fit_mqm import csv_rows

    review_delta.MARKERS.update(MARKERS)
    review_delta.MARKERS["solvus-fit"] = ("o", "#666c71", "Other reported tie endpoints")
    # The named Hasebe series, direct liquid endpoints and holdouts already
    # have their own markers.
    displayed = {(r["file"], str(r["source_row"]), r["phase"]) for r in observations}
    markers = [(r["x_observed"], r["T_K"], [SOLIDS[0], r["partner"]], r["source"]) for r in observations]
    markers.extend(
        (float(r["x_obs"]), float(r["T"]), r["pair"].split(" & "), "solvus-fit")
        for r in csv_rows(trial.refit.PARENT / "zpf.csv")
        if r["role"] == "zpf" and r["x_obs"] and r["pair"] != f"{SOLIDS[1]} & {LIQUID}"
        and (r["file"], r["row"], r["phase"]) not in displayed
    )
    return markers


def run(source, control, datasets, gustafson, output, workers):
    if output.is_relative_to(source):
        raise ValueError("Place the comparison outside the selected input bundle")
    files = verify_selected(source)
    if digest(gustafson) != GUSTAFSON_HASH:
        raise ValueError("Expected the supplied NIMS cfe_gus.tdb")
    saved, marker = stage_trial(control, datasets, output, (
        Path(__file__).name, "report_selected_seed.py", "fit_lobo_weights.py", "report_lobo_weights.py",
        "review_ferrite_benchmark.py", "review_ferrite_sources.py", "report_ferrite_sources.py",
    ))
    selection = saved.parent / source.name
    selection.mkdir()
    for name in ("manifest.json", SELECTED_XML, "review.json"):
        target = selection / name
        copyfile(source / name, target)
        expected = SELECTED_MANIFEST_HASH if name == "manifest.json" else files[name]["sha256"]
        if digest(target) != expected:
            raise ValueError(f"Wrong copied joint-013 source hash: {name}")
    reference = saved.parent / gustafson.name
    copyfile(gustafson, reference)
    if digest(reference) != GUSTAFSON_HASH:
        raise ValueError("Wrong copied Gustafson hash")

    paths = {"baseline": saved / "Fe-C.xml", "selected": selection / SELECTED_XML}
    verify_affine_change(paths["baseline"], paths["selected"])
    staged = saved.parent / "ESPEI-datasets"
    smith, darken = source_records(datasets, staged)
    groups, solvus = swartz_sources(datasets, staged)
    observations = comparison_rows(datasets, staged)
    trial, start, baseline, terms, descriptors, _, assess, review = prepare_trial(saved)
    from fit_delta import vector
    import review_delta

    selected = Database(paths["selected"])
    gust = Database(reference)
    databases = {"baseline": baseline, "selected": selected}
    changes = {name: float(selected.symbols[name]) - float(baseline.symbols[name]) for name in ("VBBH", "VBBS")}
    write_csv(output / "properties-selected.csv", verify_properties(baseline, selected, changes))
    archived = json.loads((selection / "review.json").read_text())["arms"]["offset-slope-full"]
    vectors = {"baseline": start, "selected": vector(trial, archived)}
    results = {key: {"status": "not_optimized", "coefficients": trial.refit.coefficients(trial.full(free))}
               for key, free in vectors.items()}
    activity = swartz_activity(baseline, groups, staged)
    markers = phase_markers(trial, observations, review_delta)
    review_delta.ZOOMS = review_delta.ZOOMS | {"B": ((0, .002), (800, 1130), "Dilute α-ferrite")}
    with (
        ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool,
        assess.plt.rc_context({"xtick.labelsize": 8}),
    ):
        mapped = {(key, scope): pool.submit(map_export, path, trial.refit.PARENT, phases)
                  for key, path in paths.items() for scope, phases in assess.SCOPES.items()}
        mapped.update({("gustafson", scope): pool.submit(gustafson_map, reference, trial.refit.PARENT, phases)
                       for scope, phases in assess.SCOPES.items()})
        evidence = review_fit(
            output, saved, saved / "inputs/joint-009-fe-baseline", trial, databases, vectors,
            results, terms, descriptors, assess, review, activity, solvus,
            labels=LABELS, styles=STYLES, mapped=mapped, additional_markers=markers, benchmark=gust,
        )
    for name, expected in archived["invariants"].items():
        actual = results["selected"]["invariants"][name]
        np.testing.assert_allclose(actual["T"], expected["T"], rtol=0, atol=.015)
        np.testing.assert_allclose([actual["phase_x"][p] for p in expected["phase_x"]],
                                   list(expected["phase_x"].values()), rtol=0, atol=2e-7)
    results["selected"]["peritectic_max_mu_spread_J_per_mol_component"] = check_peritectic(
        selected, results["selected"]["invariants"]["peritectic"]
    )
    databases["gustafson"] = gust
    activities = review_new_activity(output, databases, smith, darken, labels=LABELS, styles=STYLES)
    solvi = review_solvi(output, databases, observations)
    versions = {name: version(name) for name in ("pycalphad", "pycalphad-xml", "espei", "numpy", "scipy")}
    provenance = {
        "status": "not_optimized", "installed": False, "pressure_Pa": P_REF, "versions": versions,
        "selected_manifest_sha256": SELECTED_MANIFEST_HASH, "selected_xml_sha256": SELECTED_XML_HASH,
        "control_manifest_sha256": SEED_HASH, "gustafson_sha256": GUSTAFSON_HASH,
        "swartz_revision": SWARTZ_REVISION, "comparison_revision": COMPARISON_REVISION,
        "ferrite_sources": {path.as_posix(): revision for path, revision in NEW_SOURCES.items()},
    }
    render_report(output, saved, paths["selected"], reference, evidence, activities, solvi, LABELS, provenance)
    write_json(output / "review.json", evidence)
    write_json(output / "manifest.json", provenance | {
        "completion_status": "complete",
        "files": {p.relative_to(output).as_posix(): {"sha256": digest(p)}
                  for p in sorted(output.rglob("*")) if p.is_file() and p != marker},
    })
    marker.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("selected", "control", "datasets", "gustafson", "output"):
        parser.add_argument(f"--{arg}", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    run(args.selected.resolve(), args.control.resolve(), args.datasets.resolve(), args.gustafson.resolve(),
        args.output.resolve(), args.workers)
