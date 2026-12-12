"""Run two detached ESPEI ensembles on the unchanged joint-013 full-weight likelihood."""

import argparse
from importlib.metadata import version
import json
import logging
from multiprocessing import get_context
from pathlib import Path
from shutil import copyfile
from types import SimpleNamespace

from espei.error_functions.residual_base import residual_function_registry
from espei.optimizers import EmceeOptimizer
from espei.utils import PickleableTinyDB
import numpy as np
from pycalphad import Database
from scipy.optimize import least_squares
from tinydb.storages import MemoryStorage

from fit_atmospheric import (
    SWARTZ_REVISION, atmospheric_residuals, prepare_trial, stage_trial, swartz_activity, swartz_sources,
)
from review_bcc_curvature import digest, write_json
from review_selected_seed import SELECTED_MANIFEST_HASH, SELECTED_XML, verify_selected


NAMES = ("VBBH", "VBBS")
WALKERS, STEPS, WARMUP = 12, 600, 150
ENSEMBLES = ((2713, 3713, .7), (2714, 3714, 1.6))
PROBLEM = None


def make_problem(saved, groups, archived):
    from fit_atmospheric import TREATMENTS

    trial, start, baseline, terms, _, included, *_ = prepare_trial(saved)
    from fit import ACTIVITY_SIGMA
    from fit_delta import vector
    from liquid import NoSolution

    refit = trial.refit
    activity = swartz_activity(baseline, groups, saved.parent / "ESPEI-datasets")
    evaluate = atmospheric_residuals(trial, included, activity)
    selected = vector(trial, archived)
    free_names = np.array(refit.NAMES)[refit.FREE].tolist()
    indices = [free_names.index(name) for name in NAMES]
    scales = refit.SCALE[refit.FREE][indices]
    denominators = [float(row["weight_denominator"]) for row, keep in zip(terms, included, strict=True) if keep]
    n_treatments = len(TREATMENTS["delta"])
    denominators += [ACTIVITY_SIGMA*np.sqrt(n_treatments)] * n_treatments
    constant = float(np.log(np.sqrt(2*np.pi) * np.asarray(denominators)).sum())

    def full(active):
        free = selected.copy()
        free[indices] = active
        return free

    def residuals(active):
        rows = evaluate(full(active))
        if rows.shape != (590,) or not np.isfinite(rows).all():
            raise ValueError("Invalid matched residual vector")
        return rows

    return SimpleNamespace(
        residuals=residuals, full=full, original=start[indices], selected=selected[indices],
        scales=scales, refit=refit, constant=constant, no_solution=NoSolution,
        coefficients=lambda active: refit.coefficients(trial.full(full(active))),
    )


def initialize(saved, groups, archived):
    global PROBLEM
    PROBLEM = make_problem(saved, groups, archived)


class MatchedLikelihood:
    def __init__(self, database, datasets, phase_models, symbols_to_fit, data_weights):
        if len(datasets) or phase_models is not None or data_weights or tuple(symbols_to_fit) != NAMES:
            raise ValueError("Use only the prepared joint-013 objective")

    def get_likelihood(self, parameters):
        try:
            residuals = PROBLEM.residuals(parameters / PROBLEM.scales)
        except PROBLEM.no_solution:
            return -np.inf
        return -0.5 * float(residuals @ residuals) - PROBLEM.constant


class SelectedSampler(EmceeOptimizer):
    def __init__(self, database, pool, transform, starting_seed, sampler_seed, initial_scale):
        super().__init__(database, scheduler=pool)
        self.transform = transform
        self.starting_seed = starting_seed
        self.sampler_seed = sampler_seed
        self.initial_scale = initial_scale

    def initialize_new_chains(self, params, chains_per_parameter, std_deviation, deterministic=True):
        random = np.random.default_rng(self.starting_seed)
        starts = params + self.initial_scale * random.normal(size=(WALKERS, len(NAMES))) @ self.transform.T
        self.starts = starts
        return starts

    def do_sampling(self, chains, iterations):
        self.sampler.random_state = np.random.RandomState(self.sampler_seed).get_state()
        super().do_sampling(chains, iterations)


def evaluate(point):
    rows = PROBLEM.residuals(point)
    return {"Q": float(rows @ rows), "Q_inherited": float(rows[:-3] @ rows[:-3]),
            "Q_swartz_delta": float(rows[-3:] @ rows[-3:]),
            "normalized_swartz_terms": rows[-3:].tolist(),
            "coefficients": PROBLEM.coefficients(point)}


def run(source, control, datasets, output, workers):
    if output.is_relative_to(source):
        raise ValueError("Use a new directory outside the joint-013 bundle")
    files = verify_selected(source)
    saved, _ = stage_trial(control, datasets, output, (
        Path(__file__).name, "review_selected_seed.py", "report_selected_seed.py",
        "fit_lobo_weights.py", "report_lobo_weights.py", "review_ferrite_benchmark.py",
        "review_ferrite_sources.py", "report_ferrite_sources.py",
    ))
    selected_dir = saved.parent / source.name
    selected_dir.mkdir()
    for name in (SELECTED_XML, "manifest.json", "review.json"):
        copyfile(source / name, selected_dir / name)
        expected = SELECTED_MANIFEST_HASH if name == "manifest.json" else files[name]["sha256"]
        if digest(selected_dir / name) != expected:
            raise ValueError(f"Wrong copied joint-013 input hash: {name}")
    archived = json.loads((selected_dir / "review.json").read_text())["arms"]["offset-slope-full"]
    groups, _ = swartz_sources(datasets, saved.parent / "ESPEI-datasets")
    initialize(saved, groups, archived)
    refit = PROBLEM.refit
    jac = lambda z: refit.finite_difference(PROBLEM, z)
    selected_result = evaluate(PROBLEM.selected)
    np.testing.assert_allclose(selected_result["Q"], archived["Q_optimized"], atol=2e-8, rtol=0)
    deterministic = []
    for start in (PROBLEM.selected, PROBLEM.original):
        optimum = least_squares(PROBLEM.residuals, start, jac=jac, **refit.SETTINGS)
        if not optimum.success:
            raise RuntimeError(optimum.message)
        deterministic.append(evaluate(optimum.x) | {
            "start": (start * PROBLEM.scales).tolist(), "nfev": optimum.nfev, "njev": optimum.njev,
            "message": optimum.message, "optimality": optimum.optimality,
        })
    _, singular, vt = np.linalg.svd(jac(PROBLEM.selected), full_matrices=False)
    if singular[-1] <= 0:
        raise ValueError("Expected a two-dimensional sensitivity")
    transform = PROBLEM.scales[:, None] * vt.T / singular[None, :]

    print(f'Joint-013 Q={selected_result["Q"]:.12f}; deterministic replays '
          f'{[r["Q"] for r in deterministic]}', flush=True)
    registry = residual_function_registry.get_registered_residual_functions()
    stock = registry[:]
    registry[:] = [MatchedLikelihood]
    tree = PickleableTinyDB(storage=MemoryStorage)
    ensembles = []
    try:
        with get_context("spawn").Pool(workers, initializer=initialize, initargs=(saved, groups, archived)) as pool:
            for i, (start_seed, sampler_seed, scale) in enumerate(ENSEMBLES, 1):
                print(f"ESPEI ensemble {i}: {WALKERS} walkers × {STEPS} steps", flush=True)
                stem = f"ensemble-{i}"
                database = Database(selected_dir / SELECTED_XML)
                optimizer = SelectedSampler(database, pool, transform, start_seed, sampler_seed, scale)
                optimizer.save_interval = 50
                likelihood = MatchedLikelihood(database, tree, None, NAMES, {})
                np.testing.assert_allclose(EmceeOptimizer.predict(PROBLEM.selected*PROBLEM.scales,
                                                                   residual_objs=[likelihood]),
                                           -0.5*archived["Q_optimized"]-PROBLEM.constant, atol=2e-8, rtol=0)
                optimizer.fit(list(NAMES), tree, prior={"name": "zero"}, iterations=STEPS,
                              tracefile=str(output / f"{stem}-walkers.npy"),
                              probfile=str(output / f"{stem}-log-probability.npy"))
                chain, logp = optimizer.sampler.chain, optimizer.sampler.lnprobability
                assert chain.shape == (WALKERS, STEPS, len(NAMES)) and logp.shape == (WALKERS, STEPS)
                assert np.all(np.isfinite(chain)) and np.all(np.isfinite(logp))
                retained = logp[:, WARMUP:]
                walker, step = np.unravel_index(np.argmax(retained), retained.shape)
                draw = evaluate(chain[walker, step+WARMUP]/PROBLEM.scales)
                np.testing.assert_allclose(-draw["Q"]/2-PROBLEM.constant, retained[walker, step], atol=2e-8, rtol=0)
                ensembles.append({
                    "id": stem, "starting_seed": start_seed, "sampler_seed": sampler_seed,
                    "initial_scale": scale, "starts": optimizer.starts.tolist(),
                    "acceptance_fractions": optimizer.sampler.acceptance_fraction.tolist(),
                    "highest_retained": draw, "highest_retained_index": [int(walker), int(step+WARMUP)],
                })
                print(f'{stem}: best retained Q={draw["Q"]:.12f}', flush=True)
    finally:
        registry[:] = stock
        tree.close()

    write_json(output / "sampling.json", {
        "backend": "ESPEI EmceeOptimizer.fit", "names": list(NAMES), "walkers": WALKERS,
        "steps": STEPS, "warmup": WARMUP, "workers": workers, "scales": PROBLEM.scales.tolist(),
        "log_normalization": PROBLEM.constant, "initial_transform": transform.tolist(),
        "local_jacobian_singular_values": singular.tolist(), "deterministic_settings": refit.SETTINGS,
        "selected": selected_result, "deterministic": deterministic, "ensembles": ensembles,
        "source": source.name, "selected_manifest_sha256": SELECTED_MANIFEST_HASH,
        "swartz_revision": SWARTZ_REVISION, "prior": "zero log prior on feasible parameters",
        "versions": {name: version(name) for name in ("espei", "emcee", "pycalphad", "pycalphad-xml", "numpy", "scipy")},
        "files": {p.relative_to(output).as_posix(): {"sha256": digest(p)}
                  for p in sorted(output.rglob("*")) if p.is_file() and p.name != ".incomplete"},
    })


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("selected", "control", "datasets", "output"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    logging.basicConfig(level=logging.WARNING)
    run(args.selected.resolve(), args.control.resolve(), args.datasets.resolve(), args.output.resolve(), args.workers)
