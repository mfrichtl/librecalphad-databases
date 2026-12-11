"""Replay the retained δ draws and stress-test BCC curvature at matched Fe–C rows."""

import argparse
from base64 import b64encode
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
import json
import multiprocessing as mp
from pathlib import Path
from shutil import copyfile
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy.optimize import least_squares
from tinydb import where


ARMS = {"negative": -100000., "zero": 0., "positive": 100000.}
LABELS = {key: f"L₀ = {value/1000:+g} kJ/mol formula" for key, value in ARMS.items()}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2)+"\n")


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def snapshot(parent, destination):
    if (parent / ".incomplete").exists():
        raise ValueError("The input Fe–C bundle is incomplete")
    manifest = json.loads((parent / "manifest.json").read_text())
    if manifest["completion_status"] != "complete":
        raise ValueError("Expected a completed Fe–C bundle")
    for name, value in manifest["files"].items():
        path = Path(name)
        if path.is_absolute() or ".." in path.parts:
            raise ValueError(f"Invalid parent path: {name}")
        target = destination / path
        target.parent.mkdir(parents=True, exist_ok=True)
        copyfile(parent / path, target)
        if digest(target) != value["sha256"]:
            raise ValueError(f"Wrong source hash: {name}")
    copyfile(parent / "manifest.json", destination / "manifest.json")


rescore_trial = None


def init_rescore(directory):
    global rescore_trial
    sys.path.insert(0, str(directory))
    from fit_delta import Trial, verify_parent

    verify_parent()
    rescore_trial = Trial()


def likelihood(point):
    trial = rescore_trial
    refit = trial.refit
    residuals = trial.residuals(point / refit.SCALE[refit.FREE])
    assert residuals.size == 603 and np.isfinite(residuals).all()
    return -0.5 * float(residuals @ residuals) - trial.constant


def rescore(parent, output, trial, processes):
    meta = json.loads((parent / "espei.json").read_text())
    names = np.array(trial.refit.NAMES)[trial.refit.FREE].tolist()
    assert names == meta["physical_column_order"]
    chain = np.load(parent / "delta-walkers.npy", allow_pickle=False)[:, meta["discarded"]:]
    archived = np.load(parent / "delta-log-probability.npy", allow_pickle=False)[:, meta["discarded"]:]
    points, lookup = np.unique(chain.reshape((-1, len(names))), axis=0, return_inverse=True)
    with mp.get_context("spawn").Pool(processes, initializer=init_rescore, initargs=(parent,)) as pool:
        matched = np.array(pool.map(likelihood, points))[lookup].reshape(archived.shape)
    np.testing.assert_allclose(matched, archived, atol=2e-8, rtol=0)
    q = -2 * (matched + trial.constant)
    winner = np.unravel_index(np.argmax(matched), matched.shape)
    index = [int(winner[0]), int(winner[1])+meta["discarded"]]
    assert index == meta["highest_retained_index"]
    np.save(output / "rescored-log-probability.npy", matched, allow_pickle=False)
    return {"retained": int(q.size), "unique": len(points), "best_index": index, "min_Q": float(q.min()),
            "Q_quantiles_05_50_95": np.quantile(q, [.05, .5, .95]).tolist(),
            "max_abs_logp_error": float(np.max(abs(matched-archived)))}


def add_curvature(database, phase, value):
    """Cancel the linear insertion change in the FE:C endmember."""
    query = (where("phase_name") == phase) & (where("parameter_order") == 0)
    entries = database.search(query & (where("parameter_type") == "G"))
    insertion, = [r for r in entries if [[s.name for s in site] for site in r["constituent_array"]] == [["FE"], ["C"]]]
    assert not database.search(query & where("constituent_array").test(lambda arr: any(len(site) > 1 for site in arr)))
    if value:
        database._parameters.update({"parameter": insertion["parameter"]-value},
                                    query & (where("parameter_type") == "G")
                                    & (where("constituent_array") == insertion["constituent_array"]))
        database.add_parameter("L", phase, (("FE",), ("C", "VA")), 0, value)


def export_curvature(path, phase_name, value):
    """Edit just the two BCC terms, preserving the archived MQM XML expressions."""
    from liquid import parameter

    if not value:
        return
    root = ET.parse(path).getroot()
    phase = root.find(f"Phase[@id='{phase_name}']")
    candidates = [
        node for node in phase.findall("Parameter[@type='G']") if node.findtext("Order") == "0"
        and [[c.attrib["refid"] for c in site] for site in node.findall("ConstituentArray/Site")] == [["FE"], ["C"]]
    ]
    insertion, = candidates
    insertion.text = f"({insertion.text}) - ({value})"
    interaction = parameter(phase, "L", [("FE",), ("C", "VA")], str(value))
    ET.SubElement(interaction, "Order").text = "0"
    ET.indent(root)
    path.write_bytes(b'<?xml version="1.0"?>\n' + ET.tostring(root, encoding="utf-8") + b"\n")


def prepare(trial, curvature):
    from fit_delta import DeltaTangents
    from fit import PhaseFunctions, zpf_inputs

    refit = trial.refit
    seed = refit.Database(str(refit.PARENT / "seed.xml"))
    add_curvature(seed, refit.BCC, curvature)
    functions = PhaseFunctions(seed)
    x = np.array([1e-4, .0005, .002, .015, .07])
    native = trial.objective.model.base.evaluate(refit.BCC, 1750., x, trial.parent.initial)
    changed = functions.evaluate(refit.BCC, 1750., x, trial.parent.initial)
    delta_g = -curvature * x*x/(9*(1-x))
    delta_dg = -curvature * x*(2-x)/(9*(1-x)**2)
    expected = np.column_stack((delta_g, delta_g+(1-x)*delta_dg, delta_g-x*delta_dg))
    np.testing.assert_allclose(changed-native, expected, atol=3e-8, rtol=0.)
    trial.objective.model.base.functions[refit.BCC] = functions.functions[refit.BCC]
    objective = trial.objective
    entries = [entry for group in objective.zpf.values() for entry, _, _ in group]
    objective.zpf = zpf_inputs(seed, entries, trial.parent.initial)
    trial.tangent = DeltaTangents(refit, seed, trial.temperatures, trial.tangent.tangent.initial_x,
                                 objective.model.liquid)
    return float(np.max(abs(changed-native-expected)))


def check_bcc_export(trial, database, params):
    """Compare reloaded BCC energy against the fitted function, including dilute C."""
    from pycalphad import Model, calculate, variables as v

    refit = trial.refit
    model = Model(database, ["C", "FE", "VA"], refit.BCC)
    t = np.array([875., 1042., 1050., 1750., 1800.])
    x = np.array([1e-8, 1e-6, 1e-4, .0005, .002, .015, .07, .24])
    y = x / (3 * (1-x))
    by_site = {v.Y(refit.BCC, 0, "FE"): np.ones_like(x),
               v.Y(refit.BCC, 1, "C"): y, v.Y(refit.BCC, 1, "VA"): 1-y}
    points = np.column_stack([by_site[site] for site in model.site_fractions])
    actual = calculate(database, ["C", "FE", "VA"], refit.BCC, T=t, P=refit.P,
                       model=model, points=points).GM.squeeze().values
    expected = trial.objective.model.evaluate(refit.BCC, t[:, None], x, params)[..., 0]
    np.testing.assert_allclose(actual, expected, atol=2e-7, rtol=0.)
    return float(np.max(abs(actual-expected)))


def map_curves(refit, database, phases, *, phase_labels=None):
    """Keep numbered composition sets distinct when BCC separates into two branches."""
    from diagrams import COLORS
    from pycalphad import variables as v
    from pycalphad.mapping import TielineStrategy

    phase_labels = phase_labels or {}
    x, t = v.X("C"), v.T
    strategy = TielineStrategy(
        database, ["C", "FE", "VA"], phases,
        {v.P: refit.P, v.N: 1., t: (630, 1880, 4), x: (0, .28, .001)},
    )
    curves, numbered = [], set()
    for region in strategy.get_tieline_data(x, t):
        for row in region.data:
            if not np.any(np.isfinite(row.y) & (row.y != 0)):
                continue
            phase, _, number = row.phase.partition("#")
            if number:
                numbered.add(row.phase)
            curves.append((row.x, row.y, COLORS[phase_labels.get(phase, phase)]))
    invariants = []
    for node in strategy.get_invariant_data(x, t):
        temperature = float(node.y[0])
        phase_x = {phase_labels.get(phase, phase): float(carbon)
                   for phase, carbon in zip(node.phases, node.x, strict=True)}
        assert np.all(np.isfinite(list(phase_x.values())))
        if len(phase_x) != 3 or not np.allclose(node.y, temperature, atol=1e-5, rtol=0):
            continue
        if any(set(row["phase_x"]) == set(phase_x) and abs(row["T"]-temperature) < .01 for row in invariants):
            continue
        invariants.append({"T": temperature, "phase_x": phase_x})
        curves.append(([min(phase_x.values()), max(phase_x.values())], [temperature]*2, "#636363"))
    return curves, {"invariants": sorted(invariants, key=lambda row: row["T"]),
                    "numbered_composition_sets": sorted(numbered)}


def run(parent, output, processes):
    output.mkdir()
    marker = output / ".incomplete"
    marker.touch()
    snapshot_path = (output / "inputs/joint-007-delta").resolve()
    snapshot(parent, snapshot_path)
    copyfile(Path(__file__), output / "inputs/review_bcc_curvature.py")
    sys.path.insert(0, str(snapshot_path))
    from fit_delta import Trial, documents, verify_parent, vector
    from fit_mqm import TEMPLATE, csv_rows
    from liquid import make_export
    from evaluate_mqm import engines
    import review_delta
    from report_delta import EQUATIONS as DELTA_EQUATIONS
    from report_mqm import PAIR_EQUATIONS

    verify_parent()
    reference = Trial()
    refit, assess, review = engines()
    from report import EQUATIONS as BASE_EQUATIONS
    review.RUN = output
    assess.MATCHED = review_delta.LABELS = LABELS
    assess.KEYS = review_delta.KEYS = tuple(ARMS)
    assess.STYLES = review_delta.STYLES = {"negative": "--", "zero": "-", "positive": ":"}
    assess.COLORS = review_delta.COLORS = {"negative": "#305c9b", "zero": "#404647", "positive": "#a44926"}
    review_delta.write_rows = assess.write_rows = lambda name, rows: write_csv(output / name, rows)
    parent_fit = json.loads((snapshot_path / "deterministic.json").read_text())["trf"]
    start = vector(reference, parent_fit)
    no_fit = reference.scores(start)
    np.testing.assert_allclose(list(no_fit.values()), list(parent_fit["scores"].values()), atol=2e-8, rtol=0)
    replay = rescore(snapshot_path, output, reference, processes)
    write_json(output / "rescored-draws.json", replay)

    docs = documents()
    peritectics, arrests = review_delta.comparisons(refit, docs)
    parent_review = json.loads((snapshot_path / "review.json").read_text())
    zpf = csv_rows(refit.PARENT / "zpf.csv")
    fcc_rows = reference.parent.rows
    gamma = [row for group in ("gamma-liquidus-added", "gamma-solidus")
             for row in review_delta.endpoints(group, docs[group], refit.FCC, refit.LIQ)]
    assert (len(fcc_rows), len(reference.rows), len(gamma)) == (71, 15, 12)
    assert not ({(r["T"], r["phase"], r["x_observed"]) for r in fcc_rows}
                & {(r["T"], r["phase"], r["x_observed"]) for r in gamma})
    original_comp = csv_rows(snapshot_path / "composition-rows.csv")
    original_held = csv_rows(snapshot_path / "holdout-rows.csv")
    for row, source in zip(original_comp[:86], fcc_rows + reference.rows, strict=True):
        assert (row["file"], int(row["row"]), row["phase"], float(row["T"]), float(row["x_observed"])) == (
            source["file"], int(source["row"]), source["phase"], source["T"], source["x_observed"]
        )
    markers = [(float(r["x_obs"]), float(r["T"]), r["pair"].split(" & "),
                "holdout" if r["role"] == "holdout" else "solvus-fit")
               for r in zpf if r["x_obs"] and r["role"] in ("holdout", "zpf") and refit.LIQ not in r["pair"]]
    markers += [(r["x_observed"], r["T"], [refit.FCC, refit.LIQ], "old-gamma") for r in fcc_rows]
    for rows, p in ((reference.rows, refit.BCC), (gamma, refit.FCC)):
        markers += [(r["x_observed"], r["T"], [p, refit.LIQ], r["group"]) for r in rows]
    markers += [(x, r["T"], r["phase_x"], r["source"]) for r in peritectics for x in r["phase_x"].values()]
    invariant_phases = [refit.BCC, refit.FCC, refit.LIQ]
    markers += [(r["x"], r["T"], invariant_phases if r["kind"].startswith("peritectic") else invariant_phases[:2],
                 r["kind"]) for r in arrests]

    results, training, gamma_rows = {}, {}, {}
    all_maps = {scope: {} for scope in assess.SCOPES}
    databases = {}
    for key, value in ARMS.items():
        trial = Trial()
        linear_check = prepare(trial, value)
        initial_residual = trial.residuals(start)
        initial_q = float(initial_residual @ initial_residual)
        fit = least_squares(trial.residuals, start, jac=lambda z: refit.finite_difference(trial, z), **refit.SETTINGS)
        assert fit.success, fit.message
        params = trial.full(fit.x)
        coefficients = refit.coefficients(params)
        assert coefficients["VCES"] == 0.
        xml = output / f"Fe-C-{key}.xml"
        make_export(TEMPLATE, xml, "mqm", coefficients, trial.unary)
        export_curvature(xml, refit.BCC, value)
        databases[key] = db = refit.Database(str(xml))
        parity = trial.parity(fit.x, xml)
        parity["bcc_export_max_abs_G_J_per_mol"] = check_bcc_export(trial, db, params)
        scores = trial.scores(fit.x)
        np.testing.assert_allclose(sum(scores.values()), fit.cost*2, atol=2e-8, rtol=0.)
        if key == "zero":
            np.testing.assert_allclose(sum(scores.values()), sum(no_fit.values()), atol=2e-8, rtol=0.)
        comp_scores = np.r_[trial.parent.composition(params), trial.delta(params)]
        scales = np.r_[trial.parent.scales, trial.scales]
        training[key] = [
            {k: r[k] for k in ("group", "file", "row", "raw_row", "phase", "T", "P", "basis", "x_observed", "role")}
            | {"sigma_effective": float(w), "prediction": float(x), "residual": float(x-float(r["x_observed"]))}
            for r, w, x in zip(original_comp[:86], scales, comp_scores, strict=True)
        ]
        write_csv(output / f"{key}-training-composition.csv", training[key])
        gamma_t = sorted({r["T"] for r in gamma})
        ties = refit.solution_endpoints(db, [refit.FCC, refit.LIQ], gamma_t, refit.P,
                                        [r["x_observed"] for r in gamma])
        gamma_rows[key] = [
            r | {"sigma_effective": None, "prediction": ties[r["T"]][r["phase"]],
                 "residual": ties[r["T"]][r["phase"]]-r["x_observed"], "role": "same-source check"}
            for r in gamma
        ]
        write_csv(output / f"{key}-gamma-checks.csv", gamma_rows[key])
        assess.write_rows = lambda name, rows: write_csv(output / f"{key}-{name}", rows)
        held = assess.holdout_evidence(zpf, trial, {key: params}, {key: db})
        assess.retained_evidence(trial.parent, {key: params})
        identity = ("file", "row", "phase", "T", "x_obs")
        assert len(held) == 40 and [tuple(r[k] for k in identity) for r in held] == [
            tuple(r[k] for k in identity) for r in original_held
        ]
        for row in held:
            row["residual_xC"] = row[f"x_{key}"] - float(row["x_obs"])
        write_csv(output / f"{key}-holdout-rows.csv", held)
        residuals = trial.residuals(fit.x)
        assert residuals.size == 603
        write_csv(output / f"{key}-objective-terms.csv", [
            {"row": i, "scaled_residual": r} for i, r in enumerate(trial.residuals(fit.x), 1)
        ])
        map_evidence = {}
        for scope, phases in assess.SCOPES.items():
            all_maps[scope][key], map_evidence[scope] = map_curves(refit, db, phases)
        identified = review.identify_invariants({s: r["invariants"] for s, r in map_evidence.items()})
        root_errors = {}
        for name, node in identified.items():
            if node is not None:
                root = review.isolated_invariant(trial.objective.model, node, params)
                assert root is not None and abs(root-node["T"]) < .015
                root_errors[name] = abs(root-node["T"])
        if key == "zero":
            np.testing.assert_allclose(
                comp_scores, [float(r["x_trf"]) for r in original_comp[:86]], atol=2e-7, rtol=0.,
            )
            for name, node in parent_review["invariants"]["trf"].items():
                np.testing.assert_allclose(identified[name]["T"], node["T"], atol=.015, rtol=0.)
        results[key] = {"L0_J_per_mol_formula": value, "Q_before_refit": initial_q, "Q": float(fit.cost*2),
                         "scores": scores, "coefficients": coefficients, "nfev": fit.nfev,
                         "njev": fit.njev, "status": int(fit.status), "message": fit.message,
                         "holdout_RMSE_mol_pct": float(100*np.sqrt(np.mean([r["residual_xC"]**2 for r in held]))),
                         "parity": parity | {"curvature_equation_max_error_J_per_mol": linear_check,
                                              "independent_root_vs_native_K": root_errors},
                         "invariants": identified, "map_evidence": map_evidence}
        print(key, results[key]["Q"], {n: r["T"] if r else None for n, r in identified.items()}, flush=True)
    for scope, curves in all_maps.items():
        # map_figure uses any one database for element masses.
        review_delta.map_figure(assess, scope, databases | {"baseline": databases["zero"]}, curves, markers)
    chart_rows = [
        row | {f"residual_{key}": evidence[key][i]["residual"] for key in ARMS}
        for evidence in (training, gamma_rows) for i, row in enumerate(evidence["zero"])
    ]
    review_delta.composition_charts(assess, refit, databases, chart_rows[:71], chart_rows[71:86], chart_rows[86:])
    assess.write_rows = lambda name, rows: write_csv(output / name, rows)
    eutectic_arrests, _ = assess.read_eutectic_comparisons(results)
    assess.chart_arrests(eutectic_arrests)
    write_json(output / "results.json", results)
    archived = json.loads((snapshot_path / "parent/review-evidence.json").read_text())
    settings = json.loads((snapshot_path / "deterministic.json").read_text())
    run_settings = {"solver": settings["settings"], "parameter_scales": settings["parameter_scales"],
                    "versions": {name: version(name) for name in ("espei", "emcee", "pycalphad", "pycalphad-xml",
                                                                  "numpy", "scipy", "matplotlib", "symengine")}}
    write_json(output / "settings.json", run_settings)
    report(output, results, replay, BASE_EQUATIONS + PAIR_EQUATIONS + DELTA_EQUATIONS,
           peritectics, parent_review["eutectic_means_K"], archived, run_settings)
    files = {path.relative_to(output).as_posix(): {"sha256": digest(path)} for path in sorted(output.rglob("*"))
             if path.is_file() and path != marker}
    write_json(output / "manifest.json", {
        "completion_status": "complete", "assessment_status": "detached sensitivity", "installed": False,
        "parent_manifest_sha256": digest(snapshot_path / "manifest.json"), "files": files,
    })
    marker.unlink()


def table(headers, rows):
    def cells(row, tag):
        values = ("—" if x is None else f"{x:.7g}" if isinstance(x, float) else str(x) for x in row)
        return "<tr>" + "".join(f"<{tag}>{escape(x)}</{tag}>" for x in values) + "</tr>"

    return ("<table><thead>" + cells(headers, "th") + "</thead><tbody>"
            + "".join(cells(row, "td") for row in rows) + "</tbody></table>")


def csv_table(path):
    with path.open(newline="") as stream:
        headings, *rows = csv.reader(stream)
    return (f"<details><summary>{escape(path.name)} · {len(rows)} rows</summary>"
            f'<div class="rows">{table(headings, rows)}</div></details>')


def report(output, results, replay, equations, peritectics, means, archived, settings):
    def temp(info, name):
        node = info["invariants"][name]
        return node["T"] if node else None

    summaries = [
        [LABELS[key], info["Q_before_refit"], info["Q"], info["holdout_RMSE_mol_pct"], temp(info, "peritectic")]
        for key, info in results.items()
    ]
    score_rows = [[name, *(info["scores"][name] for info in results.values())]
                  for name in results["zero"]["scores"]]
    historical = {name: archived["maps"][key] for name, key in
                  (("Matched RK · ESPEI", "rk-espei"), ("Matched MQM · ESPEI", "mqm-espei"))}
    comparisons = historical | {LABELS[key]: info for key, info in results.items()}
    eutectics = []
    for label, info in comparisons.items():
        g, c = (temp(info, f"{branch} eutectic") for branch in ("graphite", "cementite"))
        eutectics.append([label, g, c, None if g is None or c is None else g-c,
                          None if g is None else g-means["graphite"], None if c is None else c-means["cementite"]])
    observed_gap = means["graphite"] - means["cementite"]
    eutectics.append(["Chicco–Thorpe heating-arrest means", means["graphite"], means["cementite"],
                      observed_gap, None, None])
    peritectic_table = table(
        ["Case", "T [K]", "xC δ", "xC γ", "xC liquid"],
        [[name, node["T"], *(node["phase_x"][phase] for phase in ("BCC_A2", "FCC_A1", "LIQUID"))]
         for name, node in [(r["source"], r) for r in peritectics]
         + [(LABELS[key], info["invariants"]["peritectic"]) for key, info in results.items()] if node],
    )
    declared_scopes = ", ".join(results["zero"]["map_evidence"])
    split_scopes = [scope for scope, data in results["positive"]["map_evidence"].items()
                    if "BCC_A2#2" in data["numbered_composition_sets"]]
    split_note = ("The +100 kJ/mol map tracks a second BCC composition set in "
                  + ", ".join(split_scopes) + ". It is an extrapolation of the trial model.") if split_scopes else ""
    reference_t = temp(results["zero"], "peritectic")
    shifts = [temp(results[key], "peritectic") - reference_t for key in ("negative", "positive")
              if temp(results[key], "peritectic") is not None]
    shift_text = ", ".join(f"{t:+.3f} K" for t in shifts)
    scores = ", ".join(f"{results[key]['Q'] - results['zero']['Q']:+.4f}" for key in ("negative", "positive"))
    lows = [float(r["T"]) for r in peritectics if r["source"] == "Revised Elliott–Benz (1961)"]
    revised_lower = lows[0] - 2.
    plot_names = ("phase-graphite", "phase-cementite", "phase-all", "delta-endpoints", "gamma-endpoints",
                  "eutectic-arrests")
    images = "\n".join(
        f'<figure><img alt="{plot}" src="data:image/png;base64,{b64encode((output / (plot+".png")).read_bytes()).decode()}">'
        f"<figcaption>{plot.replace('-', ' ').capitalize()}</figcaption></figure>"
        for plot in plot_names
    )
    row_tables = "\n".join(csv_table(path) for path in sorted(output.glob("*.csv"))
                           if not path.name.endswith("-objective-terms.csv"))
    (output / "report.html").write_text(f"""<!doctype html><html lang="en"><meta charset="utf-8">
<title>Fe–C matched BCC curvature</title><style>body{{max-width:1100px;margin:2em auto;font:15px/1.5 system-ui}}
img{{width:100%}}figure{{margin:1em 0}}pre{{white-space:pre-wrap;overflow-wrap:anywhere}}
td,th{{border:1px solid #bbb;padding:.3em;text-align:left}}table{{border-collapse:collapse}}
.rows{{overflow:auto;max-height:24em}}details{{margin:.5em 0}}</style>
<h1>Fe–C: matched BCC curvature stress test</h1>
<p>Recomputed {replay['retained']} retained ESPEI draws from joint-007-delta
({replay['unique']} unique); maximum absolute log-likelihood mismatch
{replay['max_abs_logp_error']:.3g}. Best retained Q = {replay['min_Q']:.5f}.
Best walker/step index {replay['best_index']}; retained Q 5/50/95% quantiles
{', '.join(f'{q:.4f}' for q in replay['Q_quantiles_05_50_95'])}.
No sampling extension. The common TRF start uses the saved δ-targeted TRF
coefficients; nine are refit against the same 603 weighted residuals in each arm.
All 40 whole-source holdouts and the 12 additional same-source Buckley γ endpoint
checks are unscored. Null conjugates stay null in the copied source JSONs.
VCES is fixed at zero.</p>
<p>Matched BCC CEF perturbation: y = x_C/[3(1−x_C)] on the interstitial
sublattice. Add L₀y(1−y) and subtract L₀y in Gibbs energy per formula,
giving ΔG = −L₀x_C²/[9(1−x_C)] in J/mol atoms. The BCC endmember G(FE:C)
parameter shifts by −L₀ per formula, equivalent to −L₀/3 in the insertion
coefficient inside its factor of 3. The first derivative at x_C=0
and pure-Fe Gibbs energy are unchanged by the perturbation at fixed coefficients.
The refit can move the dilute insertion parameters. The same BCC function
describes α and δ; the fixed curvature magnitudes have no uncertainty interpretation.</p>
<h2>Matched fit and peritectic</h2>
{table(["Curvature", "Q before TRF", "Q after TRF", "Holdout RMSE [mol%-points]", "Peritectic [K]"], summaries)}
{table(["Weighted score block", *[LABELS[key] for key in ARMS]], score_rows)}
{peritectic_table}
<p>The zero arm reproduces the archived objective, measured composition predictions,
and invariant temperatures. The nonzero arms change Q by {scores} and the
resolved peritectics by {shift_text} relative to zero. The zero-arm peritectic
is {revised_lower-reference_t:.2f} K below the revised Elliott–Benz lower bound.
The peritectic comparisons share historical evidence;
their x values are evaluated limits, separate from the Buckley measured endpoints.</p>
<h2>Stable and metastable eutectics</h2>
{table(["Model or source", "Graphite [K]", "Cementite [K]", "Gap [K]", "Graphite error [K]",
        "Cementite error [K]"], eutectics)}
<p>The archived matched RK/MQM comparison shares 588 terms (including 71 measured
FCC–liquid endpoints); the current MQM arms add 15 δ–liquid endpoints. Pair MQM
raises both eutectics relative to RK and narrows their separation, but the
remaining gap is large relative to the withheld {observed_gap:.2f} K.
BCC is absent from both eutectic reactions; only refit changes to shared
coefficients can change those FCC–liquid–graphite or FCC–liquid–cementite
tangents. The gap alone cannot distinguish a liquid-curvature error from
incorrect relative FCC and cementite Gibbs energies.</p>
<h2>Maps and residuals</h2>
<p>All maps at 101325 Pa ({escape(declared_scopes)}). Plot phase scope and source markers are the same in
the overview and each zoom; graphite-allowed, graphite-suppressed, and
unrestricted condensed maps are separate. {escape(split_note)}</p>
{images}
<h2>Source rows and signed residuals</h2>
<p>Composition residuals are prediction minus measurement in mole fraction
in the tables, or mol%-points in the figures. Whole-source holdout residuals
use the matching phase restriction. Pressure is nominal unless specified by the source.
Gamma checks share Buckley's campaign and are not whole-source holdouts.</p>
{row_tables}
<details><summary>Retained objective and exact pair equations</summary><pre>{escape(equations)}</pre></details>
<details><summary>Numerical settings and engine versions</summary><pre>{escape(json.dumps(settings, indent=2))}</pre></details>
<details><summary>Full coefficients, parity and invariant checks</summary><pre>{escape(json.dumps(results, indent=2))}</pre></details>
<h2>Ranked improvements</h2>
<ol>
<li>Resolve the peritectic evidence first. Retrieve the 1962 JISI exchange and
the run-level Fig. A crosswalk and calibration; Adcock's Table II is raw EMF.
Check new δ–liquid and δ–γ measurements jointly with the dilute α solvus
holdouts before releasing another BCC parameter.</li>
<li>Constrain both eutectic tangents with independent liquid mixing enthalpy
and γ/liquid endpoints and activities. Recompare matched RK and MQM using
those rows and hold out the full Chicco–Thorpe arrest source. A fitted gap
alone would not validate liquid short-range order.</li>
<li>Add off-eutectic liquid–cementite or independent formation Gibbs evidence.
Check Browning and the cementite Cp baseline separately before shifting
cementite to compensate for the liquid. Recheck all three condensed scopes.</li>
</ol>
<p>Replay from the database repository with the recorded engines and a fresh output directory:</p>
<pre>bundle=/path/to/this/bundle
PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \\
PYTHONPATH="$PWD" python "$bundle/inputs/review_bcc_curvature.py" \\
  --parent "$bundle/inputs/joint-007-delta" --output /path/to/new-run</pre></html>""")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--processes", type=int, default=5)
    args = parser.parse_args()
    run(args.parent, args.output, args.processes)
