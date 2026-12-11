"""Evaluate the unmodified Gustafson TDB on the atmospheric Fe–C review rows."""

from collections import defaultdict
from functools import lru_cache
from types import SimpleNamespace

import numpy as np
from pycalphad import Database, Workspace, variables as v
from tinydb.storages import MemoryStorage

from fit_pressure import CEMENTITE, COMPONENTS, GRAPHITE, LIQUID, P_REF, SOLIDS
from review_bcc_curvature import map_curves


PHASES = {GRAPHITE: "GRAPHITE", CEMENTITE: "CEMENTITE"}
BCC, FCC = SOLIDS


def gustafson_map(path, diagrams_dir, phases):
    import sys

    sys.dont_write_bytecode = True
    sys.path.insert(0, str(diagrams_dir))
    return map_curves(SimpleNamespace(P=P_REF), Database(path),
                      [PHASES.get(phase, phase) for phase in phases],
                      phase_labels={value: key for key, value in PHASES.items()})


def pair_endpoints(db, requested, phase_names=PHASES):
    from report import solution_endpoints

    endpoints = {}
    for pair, rows in requested.items():
        phases = [phase_names.get(phase, phase) for phase in pair]
        observed = [x for _, x in rows]
        result = solution_endpoints(db, phases, sorted({t for t, _ in rows}), P_REF, observed)
        endpoints.update({(pair, t, phase): values[mapped]
                          for t, values in result.items()
                          for phase, mapped in zip(pair, phases, strict=True)})
    return endpoints


def check_peritectic(db, node):
    conditions = {v.T: node["T"], v.P: P_REF, v.N: 1.}
    potentials = np.array([
        Workspace(db, COMPONENTS, [phase], conditions | {v.X("C"): x}).get(v.MU("C"), v.MU("FE"))
        for phase, x in node["phase_x"].items()
    ])
    spread = np.ptp(potentials, axis=0)
    np.testing.assert_allclose(spread, 0., rtol=0, atol=1e-3)
    return float(max(spread))


def populate_benchmark(db, trial, objective, swartz, held, gamma, external):
    """Use the same physical residuals, with explicit unavailable pressure rows."""
    from espei.utils import PickleableTinyDB
    from fit import calculate_zpf_driving_forces, get_zpf_data

    @lru_cache(maxsize=None)
    def potential(phase, t, x):
        return Workspace(db, COMPONENTS, [phase], {v.T: t, v.P: P_REF, v.N: 1, v.X("C"): x})

    @lru_cache(maxsize=None)
    def unary(element, phase, t):
        return float(Workspace(db, [element, "VA"], [phase],
                               {v.T: t, v.P: P_REF, v.N: 1}).get(v.MU(element)))

    @lru_cache(maxsize=None)
    def cementite(t):
        return float(potential("CEMENTITE", t, .25).get("GM"))

    def activity(phase, element, t, x, observed):
        ref = unary(element, "GRAPHITE" if element == "C" else LIQUID, t)
        difference = float(potential(phase, t, x).get(v.MU(element))) - ref
        return difference - float(v.R)*t*np.log(observed), np.exp(difference/(float(v.R)*t))

    native, partners = {}, {}
    for entry, doc, zpf in trial.objective.zpf["zpf"]:
        if zpf is None:
            partner, = set(doc["phases"]) & PHASES.keys()
            solution, = set(doc["phases"]) - PHASES.keys()
            partners[entry["path"]] = (partner, solution)
            continue
        tree = PickleableTinyDB(storage=MemoryStorage)
        tree.insert(doc)
        data, = get_zpf_data(db, COMPONENTS, doc["phases"], tree, {})
        (residuals,), _ = calculate_zpf_driving_forces([data], np.array([]))
        vertices = [(i, phase) for i, region in enumerate(doc["values"], 1) for phase, _, _ in region]
        native.update({(entry["path"], str(i), phase): float(r)
                       for (i, phase), r in zip(vertices, residuals, strict=True)})

    requested = defaultdict(list)
    composition = []
    for row in objective:
        if row["kind"] == "reported composition endpoint":
            host = BCC if row["source"].startswith("delta-") else FCC
            composition.append((row, (host, LIQUID), float(row["T_K"]), float(row["observation"])))
    checks = [(r, tuple(r["pair"].split(" & ")), float(r["T"]), float(r["x_obs"])) for r in held]
    checks += [(r, (FCC, LIQUID), float(r["T"]), float(r["x_observed"])) for r in gamma]
    checks += [(r, (BCC, CEMENTITE), float(r["T"]), float(r["x_obs"])) for r in external]
    for _, pair, t, x in composition + checks:
        requested[tuple(sorted(pair))].append((t, x))
    endpoints = pair_endpoints(db, requested)
    for row, pair, t, _ in checks:
        row["x_gustafson"] = endpoints[tuple(sorted(pair)), t, row["phase"]]
    for row, pair, t, _ in composition:
        row["prediction_gustafson"] = endpoints[tuple(sorted(pair)), t, row["phase"]]

    for row in objective:
        t, p = float(row["T_K"]), float(row["P_Pa"])
        kind, phase, obs = row["kind"], row["phase"], float(row["observation"])
        residual, predicted = None, None
        if p == P_REF and row["role"] == "fit":
            if kind.endswith(" activity"):
                residual, predicted = activity(phase, kind.split()[0], t, float(row["x_observed"]), obs)
            elif kind == "Browning reaction":
                predicted = cementite(t) - .75*unary("FE", BCC, t) - .25*unary("C", "GRAPHITE", t)
                residual = predicted - obs
            elif kind == "Observed tangent":
                partner, solution = partners[row["file"]]
                assert phase == partner
                mu_c, mu_fe = map(float, potential(solution, t, float(row["x_observed"])).get(v.MU("C"), v.MU("FE")))
                residual = mu_c - unary("C", "GRAPHITE", t) if partner == GRAPHITE else .25*mu_c + .75*mu_fe - cementite(t)
                predicted = residual
            elif kind == "ESPEI ZPF":
                residual = predicted = native[row["file"], str(row["source_row"]), phase]
            elif kind == "reported composition endpoint":
                predicted = row["prediction_gustafson"]
                residual = None if predicted is None else predicted - obs
            else:
                raise ValueError(f"Unknown matched benchmark observable: {kind}")
            if residual is not None and not np.isfinite(residual):
                raise ValueError(f"Nonfinite benchmark residual: {row['file']}:{row['source_row']}")
        row["prediction_gustafson"] = predicted
        row["residual_gustafson"] = residual
        row["scaled_gustafson"] = None if residual is None else residual/float(row["weight_denominator"])

    for row in swartz:
        row["residual_gustafson"], row["prediction_gustafson"] = activity(BCC, "C", row["T"], row["x"], row["obs"])
