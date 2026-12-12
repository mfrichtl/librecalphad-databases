"""Review the joint-013 ESPEI sampling run against its deterministic fit and Gustafson."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from multiprocessing import get_context
from pathlib import Path
from shutil import copyfile

from espei.datasets import load_datasets
import numpy as np
from pycalphad import Database

from fit_atmospheric import (
    SWARTZ_SOLVUS, SYSTEM, TREATMENTS, export_slopes, prepare_trial, swartz_activity, verify_properties,
)
from fit_lobo_weights import comparison_rows, map_export
from report_atmospheric import review_fit, save_figure
from report_selected_mcmc import render_report
from review_bcc_curvature import digest, write_csv, write_json
from review_ferrite_benchmark import gustafson_map
from review_ferrite_sources import GUSTAFSON_HASH, review_new_activity, review_solvi, source_records
from review_selected_seed import SELECTED_XML, phase_markers
from sample_selected_seed import NAMES


LABELS = {
    "baseline": "Joint-011 control", "selected": "Joint-013 seed", "deterministic": "TRF replay",
    "mcmc": "Highest retained ESPEI draw", "gustafson": "Gustafson (1985)",
}
STYLES = {"baseline": ":", "selected": "-", "deterministic": (0, (1, 4)),
          "mcmc": "-.", "gustafson": "--"}


def autocorrelation_steps(retained):
    """Average per-walker autocorrelations and truncate at the first nonpositive lag pair."""
    length = retained.shape[1]
    centered = retained - retained.mean(axis=1, keepdims=True)
    spectrum = np.fft.rfft(centered, n=2*length, axis=1)
    autocovariance = np.fft.irfft(abs(spectrum)**2, axis=1)[:, :length]
    mean = (autocovariance / autocovariance[:, :1]).mean(axis=0)
    pairs = mean[:2*(length//2)].reshape(-1, 2, len(NAMES)).sum(axis=1)
    estimates = []
    for series in pairs.T:
        stop = np.flatnonzero(series <= 0)
        estimates.append(float(2*series[:stop[0] if stop.size else len(series)].sum()-1))
    return estimates


def sampler_diagnostics(run, output, settings):
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(3, len(settings["ensembles"]), figsize=(12, 7), layout="constrained",
                             sharex=True, sharey="row", squeeze=False)
    warmup = settings["warmup"]
    checks = []
    for ensemble, panels in zip(settings["ensembles"], axes.T, strict=True):
        name = ensemble["id"]
        chain = np.load(run / f"{name}-walkers.npy", allow_pickle=False)
        logp = np.load(run / f"{name}-log-probability.npy", allow_pickle=False)
        shape = (settings["walkers"], settings["steps"])
        assert chain.shape == (*shape, len(NAMES)) and logp.shape == shape
        assert np.all(np.isfinite(chain)) and np.all(np.isfinite(logp))
        w, step = ensemble["highest_retained_index"]
        assert step >= warmup and logp[w, step] == logp[:, warmup:].max()
        checks.append({
            "ensemble": name,
            "mean_acceptance": float(np.mean(ensemble["acceptance_fractions"])),
            "tau_steps": autocorrelation_steps(chain[:, warmup:]),
            "coefficient_quantiles_05_50_95": np.quantile(chain[:, warmup:], [.05, .5, .95], axis=(0, 1)).tolist(),
        })
        for panel, values, label in zip(panels, [*np.moveaxis(chain, -1, 0), logp],
                                         ("VBBH [J/mol C]", "VBBS [J/(mol C K)]", "Log probability"), strict=True):
            panel.plot(values.T, lw=.55, alpha=.45)
            panel.axvline(warmup, color="black", lw=.8, ls="--")
            panel.set_ylabel(label)
            panel.grid(alpha=.15)
        panels[0].set_title(name.capitalize())
        panels[-1].set_xlabel("Step (zero based)")
    save_figure(output, fig, "walker-traces")
    return checks


def run_review(run, datasets, gustafson, workers):
    if not (run / ".incomplete").is_file() or (run / "manifest.json").exists():
        raise ValueError("Expected a sampled run awaiting review")
    settings = json.loads((run / "sampling.json").read_text())
    for name, record in settings["files"].items():
        path = Path(name)
        if path.is_absolute() or ".." in path.parts or digest(run / path) != record["sha256"]:
            raise ValueError(f"Wrong sampling evidence: {name}")
    if digest(gustafson) != GUSTAFSON_HASH:
        raise ValueError("Expected the supplied NIMS cfe_gus.tdb")
    output = run / "comparison"
    output.mkdir()
    reference = output / gustafson.name
    copyfile(gustafson, reference)
    assert digest(reference) == GUSTAFSON_HASH
    for name in (Path(__file__).name, "report_selected_mcmc.py", "review_ferrite_sources.py"):
        copyfile(Path(__file__).with_name(name), output / name)

    saved = run / "inputs" / "joint-011-pressure"
    selected_xml = run / "inputs" / settings["source"] / SELECTED_XML
    trial, start, original, terms, descriptions, _, assess, review = prepare_trial(saved)
    from fit_delta import vector
    import review_delta

    highest = min(settings["ensembles"], key=lambda entry: entry["highest_retained"]["Q"])
    parameters = {"selected": settings["selected"],
                  "deterministic": min(settings["deterministic"], key=lambda fit: fit["Q"]),
                  "mcmc": highest["highest_retained"]}
    vectors = {"baseline": start, **{key: vector(trial, fit) for key, fit in parameters.items()}}
    paths = {"baseline": saved / "Fe-C.xml", "selected": selected_xml}
    selected = Database(selected_xml)
    databases = {"baseline": original, "selected": selected}
    results = {"baseline": {"status": "not_optimized", "coefficients": trial.refit.coefficients(trial.full(start))},
               **{key: record.copy() for key, record in parameters.items()}}
    for key in ("deterministic", "mcmc"):
        paths[key] = output / f"Fe-C-{key}.xml"
        coefficients = {name: parameters[key]["coefficients"][name] for name in NAMES}
        databases[key] = export_slopes(selected_xml, paths[key], coefficients)
        differences = {name: value-float(selected.symbols[name]) for name, value in coefficients.items()}
        write_csv(output / f"properties-{key}.csv", verify_properties(selected, databases[key], differences))

    staged = run / "inputs" / "ESPEI-datasets"
    comparison_inputs = output / "ESPEI-datasets"
    observations = comparison_rows(datasets, comparison_inputs)
    smith, darken = source_records(datasets, comparison_inputs)
    groups = {
        (SYSTEM / f"activity/BCC_A2/C-FE-ACR_C-BCC_A2-Swartz1969-{branch}-t{number:02d}.json").as_posix():
        f"Swartz {branch} {number}"
        for branch, treatments in TREATMENTS.items() for number in treatments
    }
    solvus, = load_datasets([staged / SWARTZ_SOLVUS])
    activity = swartz_activity(original, groups, staged)
    gust = Database(reference)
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
            output, saved, saved / "inputs/joint-009-fe-baseline", trial, databases, vectors, results,
            terms, descriptions, assess, review, activity, solvus, labels=LABELS, styles=STYLES,
            mapped=mapped, additional_markers=markers, benchmark=gust,
        )
    databases["gustafson"] = gust
    activities = review_new_activity(output, databases, smith, darken, labels=LABELS, styles=STYLES)
    solvi = review_solvi(output, databases, observations)
    diagnostics = sampler_diagnostics(run, output, settings)
    evidence |= {"sampling_diagnostics": diagnostics, "selected_ensemble": highest["id"]}
    write_json(output / "review.json", evidence)
    render_report(output, saved, reference, settings, evidence, activities, solvi, LABELS)
    write_json(run / "manifest.json", {
        "completion_status": "complete", "installed": False,
        "sampling_sha256": digest(run / "sampling.json"), "gustafson_sha256": GUSTAFSON_HASH,
        "files": {p.relative_to(run).as_posix(): {"sha256": digest(p)}
                  for p in sorted(run.rglob("*")) if p.is_file() and p.name != ".incomplete"},
    })
    (run / ".incomplete").unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("run", "datasets", "gustafson"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    run_review(args.run.resolve(), args.datasets.resolve(), args.gustafson.resolve(), args.workers)
