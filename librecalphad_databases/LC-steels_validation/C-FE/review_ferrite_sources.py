"""Compare new Fe–C ferrite evidence and a detached constant-insertion refit."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from multiprocessing import get_context
from pathlib import Path
from shutil import copyfile
import subprocess
from types import SimpleNamespace

import numpy as np
from espei.datasets import load_datasets
from pycalphad import Database, Workspace, variables as v
from scipy.optimize import brentq, least_squares

from fit_atmospheric import (
    SEED_HASH, SWARTZ_REVISION, SYSTEM, TREATMENTS, export_slopes, prepare_trial,
    stage_trial, swartz_activity, swartz_sources, verify_properties,
)
from fit_lobo_weights import comparison_rows, map_export
from fit_pressure import COMPONENTS, GRAPHITE, P_REF, SOLIDS
from report_atmospheric import review_fit, save_figure
from report_lobo_weights import wt_ppm
from review_bcc_curvature import digest, write_csv, write_json
from review_ferrite_benchmark import PHASES, gustafson_map, pair_endpoints


BCC, FCC = SOLIDS
LABELS = {"baseline": "Pinned", "without-smith": "VBBH, Smith held", "with-smith": "VBBH, Smith fitted",
          "gustafson": "Gustafson (1985)"}
STYLES = dict(zip(LABELS, ("-", ":", "--", "-."), strict=True))
ACTIVITY = SYSTEM / "activity/BCC_A2"
SMITH = ACTIVITY / "C-FE-ACR_C-BCC_A2-Smith1962-619C-fig-6-reduced.json"
DARKEN = ACTIVITY / "C-FE-WEIGHT_GAIN_PPM-DarkenRyba1979-fig-4-low-gain.json"
NEW_SOURCES = {SMITH: "c658049", DARKEN: "f73fb9c"}
GUSTAFSON_HASH = "a218b44222fa6539f4443429007a931cc8cc9aa64c7a78a76916dcd3a3e54bad"
MARKERS = {"Hasebe": ("o", "#224b72", "Hasebe"), "Smith": ("D", "#7c4511", "Smith (gas-derived)"),
           "Lobo–Geiger": ("^", "#863868", "Lobo–Geiger (gas-imposed)")}


def source_records(repo, stage):
    relative = (*NEW_SOURCES, ACTIVITY / "C-FE-RP_CH4_H2-BCC_A2-Smith1962-fig-6.json",
                Path("datasets/1-unary/C/equilibrium-thermochemical/Wagman1945/"
                     "C-LOG10_KP_CH4_FORM-GRAPHITE-Wagman1945-800-900K.json"))
    for path in relative:
        destination = stage / path
        destination.parent.mkdir(parents=True, exist_ok=True)
        revision = NEW_SOURCES.get(path, NEW_SOURCES[SMITH])
        destination.write_bytes(subprocess.check_output(["git", "-C", str(repo), "show", f"{revision}:{path}"]))
    smith, = load_datasets([stage / SMITH])
    darken, = load_datasets([stage / DARKEN], include_disabled=True)
    assert smith["output"] == "ACR_C" and np.size(smith["values"]) == 3
    assert darken["output"] == "WEIGHT_GAIN_PPM" and np.size(darken["values"]) == 12
    assert darken["disabled"] and darken["conditions"]["P"] == -1
    assert darken["comparison"]["nominal_model_pressure_pa"] == P_REF
    return smith, darken


def fit_offsets(trial, start, included, swartz, smith, database):
    from espei.error_functions.activity_error import target_chempots_from_activity
    from fit import ACTIVITY_SIGMA

    cond = smith["conditions"]
    t = cond["T"]
    ref = Workspace(database, ["C", "VA"], [GRAPHITE], {v.T: t, v.P: float(P_REF), v.N: 1.})
    targets = np.asarray(target_chempots_from_activity(
        "C", np.asarray(smith["values"]).ravel(), np.full(3, t), ref), dtype=float)
    delta = [r for r in swartz if "delta" in r["group"]]
    td, xd, targetd = (np.array([r[key] for r in delta]) for key in ("T", "x", "target"))
    groups = [np.array([r["group"] == f"Swartz delta {n}" for r in delta]) for n in TREATMENTS["delta"]]
    refit = trial.refit
    index = list(np.array(refit.NAMES)[refit.FREE]).index("VBBH")
    evaluate = trial.objective.model.evaluate

    def residuals(vector):
        params = trial.full(vector)
        r_delta = evaluate(BCC, td, xd, params)[:, 1] - targetd
        r_smith = evaluate(BCC, t, cond["X_C"], params)[:, 1] - targets
        return np.r_[trial.residuals(vector)[included],
                     [np.mean(r_delta[group])/(ACTIVITY_SIGMA*np.sqrt(3)) for group in groups],
                     np.mean(r_smith)/ACTIVITY_SIGMA]

    vectors, results = {"baseline": start}, {"baseline": {"status": "not_optimized"}}
    for key, weight in (("without-smith", 0.), ("with-smith", 1.)):
        def active(value):
            vector = start.copy()
            vector[index] = value[0]
            residual = residuals(vector)
            residual[-1] *= weight
            return residual

        jac = lambda value: refit.finite_difference(SimpleNamespace(residuals=active), value)
        result = least_squares(active, start[[index]], jac=jac, **refit.SETTINGS)
        vector = start.copy()
        vector[index] = result.x[0]
        vectors[key] = vector
        results[key] = {"smith_objective_weight": weight, "success": bool(result.success), "status": result.status,
                        "message": result.message, "nfev": result.nfev, "njev": result.njev,
                        "optimality": result.optimality, "jacobian_norm": float(np.linalg.norm(result.jac))}
    for key, vector in vectors.items():
        residual = residuals(vector)
        results[key].update(coefficients=refit.coefficients(trial.full(vector)),
                            Q_inherited=float(residual[:-4] @ residual[:-4]),
                            Q_swartz_delta=float(residual[-4:-1] @ residual[-4:-1]),
                            Q_smith=float(residual[-1]**2), Q_matched=float(residual @ residual),
                            Q_optimized=float(residual[:-1] @ residual[:-1] +
                                              results[key].get("smith_objective_weight", 1.)*residual[-1]**2))
    return vectors, results


def review_new_activity(output, databases, smith, darken, *, labels=LABELS, styles=STYLES):
    from matplotlib import pyplot as plt

    rows = []
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    for (name, doc, mass_gain), (ax, err_ax) in zip(
        (("Smith (1962)", smith, False), ("Darken–Ryba (1979)", darken, True)), axes, strict=True
    ):
        conditions = doc["conditions"]
        t = conditions["T"]
        values = np.asarray(doc["values"]).ravel()
        if mass_gain:
            act, obs = np.array(conditions["AC_C_PLOT"]), values
        else:
            act, obs = values, wt_ppm(np.array(conditions["X_C"]))
        basis = "mass gain per initial mass" if mass_gain else "total carbon by mass"
        ax.scatter(act, obs, c="black", s=20, label="Measured")
        c = {v.T: t, v.P: P_REF, v.N: 1.}
        grid = np.linspace(act.min(), act.max(), 41)
        for key, db in databases.items():
            phase = PHASES[GRAPHITE] if key == "gustafson" else GRAPHITE
            gr = float(Workspace(db, ["C", "VA"], [phase], c).get(v.MU("C")))
            bcc = Workspace(db, COMPONENTS, [BCC], c | {v.X("C"): .0002})

            def prediction(activity):
                target = gr + float(v.R)*t*np.log(activity)

                def error(x):
                    bcc.conditions[v.X("C")] = x
                    return float(bcc.get(v.MU("C"))) - target

                w = wt_ppm(brentq(error, 1e-6, .003, xtol=1e-13))
                return w/(1-w/1e6) if mass_gain else w

            predicted = np.array([prediction(a) for a in act])
            ax.plot(grid, [prediction(a) for a in grid], ls=styles[key], label=labels[key])
            err_ax.scatter(act, predicted-obs, s=14)
            for i, (a, y, yhat) in enumerate(zip(act, obs, predicted, strict=True), 1):
                rows.append({"source": name, "file": str(DARKEN if mass_gain else SMITH), "row": i, "T_K": t,
                             "P_model_Pa": P_REF, "a_C": a, "basis": basis, "observed_ppm": y,
                             "model": key, "predicted_ppm": yhat, "residual_ppm": yhat-y})
        ax.set(xlabel="Graphite-relative carbon activity", ylabel=f"{basis.capitalize()} [ppm]", title=name)
        err_ax.set(xlabel="Graphite-relative carbon activity", ylabel="Predicted − observed [ppm]")
        err_ax.axhline(0, color=".6", lw=.7)
    axes[0, 0].legend(fontsize=8)
    save_figure(output, fig, "new-ferrite-activities")
    write_csv(output / "new-ferrite-activities.csv", rows)
    return rows


def review_solvi(output, databases, observations):
    requested = defaultdict(list)
    for row in observations:
        requested[tuple(sorted((BCC, row["partner"])))].append((row["T_K"], row["x_observed"]))
    rows = []
    for key, db in databases.items():
        endpoints = pair_endpoints(db, requested, PHASES if key == "gustafson" else {})
        for row in observations:
            prediction = endpoints[tuple(sorted((BCC, row["partner"]))), row["T_K"], row["phase"]]
            rows.append(row | {"model": key, "x_predicted": prediction,
                               "relative_error": None if prediction is None else prediction/row["x_observed"]-1})
    write_csv(output / "ferrite-endpoints.csv", rows)
    return rows


def run(seed, datasets, gustafson, output, workers):
    if digest(gustafson) != GUSTAFSON_HASH:
        raise ValueError("Expected the supplied NIMS cfe_gus.tdb")
    saved, marker = stage_trial(seed, datasets, output, (
        Path(__file__).name, "fit_lobo_weights.py", "report_lobo_weights.py", "review_ferrite_benchmark.py",
        "report_ferrite_sources.py",
    ))
    reference = saved.parent / "cfe_gus.tdb"
    copyfile(gustafson, reference)
    assert digest(reference) == GUSTAFSON_HASH
    staged = saved.parent / "ESPEI-datasets"
    smith, darken = source_records(datasets, staged)
    groups, solvus = swartz_sources(datasets, staged)
    observations = comparison_rows(datasets, staged)
    trial, start, baseline, terms, descriptors, included, assess, review = prepare_trial(saved)
    activity = swartz_activity(baseline, groups, staged)
    vectors, results = fit_offsets(trial, start, included, activity, smith, baseline)
    versions = {name: version(name) for name in ("pycalphad", "pycalphad-xml", "espei", "numpy", "scipy")}
    write_json(output / "optimization.json", {"versions": versions, "results": results,
                                             "initial": results["baseline"]["coefficients"],
                                             "settings": trial.refit.SETTINGS, "central_difference_step": 2e-4,
                                             "scales": trial.refit.coefficients(trial.refit.SCALE)})
    if any(not result.get("success", True) for result in results.values()):
        raise RuntimeError("Offset fit failed; see optimization.json")

    paths = {"baseline": saved / "Fe-C.xml"}
    dbs = {"baseline": baseline}
    for key in ("without-smith", "with-smith"):
        paths[key] = output / f"Fe-C-{key}.xml"
        value = results[key]["coefficients"]["VBBH"]
        dbs[key] = export_slopes(paths["baseline"], paths[key], {"VBBH": value})
        changes = {"VBBH": value-float(baseline.symbols["VBBH"])}
        write_csv(output / f"properties-{key}.csv", verify_properties(baseline, dbs[key], changes))
    gust = Database(reference)
    with ProcessPoolExecutor(workers, mp_context=get_context("spawn")) as pool:
        mapped = {(key, scope): pool.submit(map_export, path, trial.refit.PARENT, phases)
                  for key, path in paths.items() for scope, phases in assess.SCOPES.items()}
        mapped.update({("gustafson", scope): pool.submit(gustafson_map, reference, trial.refit.PARENT, phases)
                       for scope, phases in assess.SCOPES.items()})
        import review_delta

        review_delta.MARKERS.update(MARKERS)
        markers = [(r["x_observed"], r["T_K"], [BCC, r["partner"]], r["source"]) for r in observations]
        evidence = review_fit(output, saved, saved / "inputs/joint-009-fe-baseline", trial, dbs, vectors,
                              results, terms, descriptors, assess, review, activity, solvus,
                              labels=LABELS, styles=STYLES, mapped=mapped, additional_markers=markers, benchmark=gust)
    dbs["gustafson"] = gust
    new_rows = review_new_activity(output, dbs, smith, darken)
    solvus_rows = review_solvi(output, dbs, observations)
    from report_ferrite_sources import render_report

    render_report(output, saved, reference, evidence, new_rows, solvus_rows, LABELS)
    write_json(output / "review.json", evidence)
    write_json(output / "manifest.json", {
        "completion_status": "complete", "installed": False, "parent_manifest_sha256": SEED_HASH,
        "gustafson_sha256": GUSTAFSON_HASH, "versions": versions, "swartz_revision": SWARTZ_REVISION,
        "new_sources": {str(path): revision for path, revision in NEW_SOURCES.items()},
        "files": {p.relative_to(output).as_posix(): {"sha256": digest(p)}
                  for p in sorted(output.rglob("*")) if p.is_file() and p != marker},
    })
    marker.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("seed", "datasets", "gustafson", "output"):
        parser.add_argument(f"--{argument}", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    run(args.seed.resolve(), args.datasets.resolve(), args.gustafson.resolve(), args.output.resolve(), args.workers)
