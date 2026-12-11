"""Review the matched Fe–C slope fits and their reloaded XML exports."""

from collections import defaultdict
from html import escape

import numpy as np
from pycalphad import Workspace, variables as v

from fit_atmospheric import ARMS, LABELS, add_swartz_results, bind_pressure
from fit_pressure import CEMENTITE, COMPONENTS, P_REF, verify_cementite_residual
from review_bcc_curvature import map_curves, write_csv
from review_fe_baseline import compare_rows


def native_activity_check(database, objective, params):
    """Compare one actual inherited observation per activity source and pressure."""
    chosen = {}
    for index, row in enumerate(objective.activity):
        chosen.setdefault((row["group"], row["P"]), (index, row))
    raw = objective.raw_activity(params)
    errors = []
    for index, row in chosen.values():
        conditions = {v.T: row["T"], v.P: row["P"], v.N: 1.}
        mu = v.MU(row["component"])
        native = Workspace(database, COMPONENTS, [row["phase"]],
                           conditions | {v.X("C"): row["x"]}).get(mu)
        if row["component"] == "FE":
            reference = Workspace(database, ["FE", "VA"], [row["phase"]], conditions).get(mu)
        else:
            reference = Workspace(database, ["C", "VA"], ["GRAPHITE_A9"], conditions).get(mu)
        expected = native - reference - float(v.R)*row["T"]*np.log(row["obs"])
        errors.append(float(raw[index] - expected))
    np.testing.assert_allclose(errors, 0, rtol=0, atol=1e-3)
    return {"probes": len(errors), "max_abs_error_J_per_mol_component": max(map(abs, errors))}


def source_metrics(rows, keys, *, endpoints=False):
    groups = defaultdict(list)
    for row in rows:
        groups[(row["source"], row["units"], row["role"])].append(row)
    metrics = []
    for (source, units, role), selected in groups.items():
        record = {"source": source, "role": role, "units": units, "n": len(selected)}
        for key in keys:
            errors = [r[f"residual_{key}"] for r in selected if r[f"residual_{key}"] is not None]
            record[f"coverage_{key}"] = len(errors)
            record[f"RMSE_{key}"] = (100 if endpoints else 1)*float(np.sqrt(np.mean(np.square(errors)))) if errors else None
            if not endpoints:
                scaled = [r[f"scaled_{key}"] for r in selected if r["role"] == "fit"]
                record[f"Q_{key}"] = None if None in scaled else sum(value**2 for value in scaled)
        metrics.append(record)
    return metrics


def review_fit(output, saved, parent, trial, databases, vectors, results, terms, descriptors,
               assess, review, activity, solvus, *, labels=LABELS, styles=None, mapped=None,
               additional_markers=(), benchmark=None):
    import json
    from pycalphad import Database
    from fit_delta import documents, restricted_ties
    from fit_mqm import csv_rows
    from report import compound_root
    import review_delta

    refit = trial.refit
    archive = json.loads((saved / "results.json").read_text())
    volumes = archive["volumes_V0_VA"]
    ambient = Database(parent / "Fe-C.xml")
    assess.write_rows = review_delta.write_rows = lambda name, rows: write_csv(output / name, rows)
    assess.save_figure = lambda fig, name: save_figure(output, fig, name)
    keys = tuple(databases)
    review_delta.KEYS, review_delta.LABELS = keys, labels
    review_delta.STYLES = styles or {"baseline": ":", "bcc": "--", "bcc-fcc": "-"}
    comparisons, arrests = review_delta.comparisons(refit, documents())
    zpf = csv_rows(refit.PARENT / "zpf.csv")
    gamma = csv_rows(parent / "gamma-checks.csv")
    objective = [
        term | {"source": row.get("source", row.get("group")),
                "units": row.get("residual_units", "mole fraction"),
                "role": "fit" if term["scored_reported_only"] == "True" else "missing endpoint audit",
                "x_observed": row["x_observed"], "observation": row.get("observation", row["x_observed"])}
        for term, row in zip(terms, descriptors, strict=True)
    ]
    maps = {scope: {} for scope in assess.SCOPES}
    swartz = []
    for row in activity:
        swartz.append(row | {"source": row["group"], "units": "J/mol C",
                             "role": "grouped fit specimen" if "delta" in row["group"] else "overlapping comparison"})
    for key, db in databases.items():
        params = trial.full(vectors[key])
        for name, value in results[key]["coefficients"].items():
            np.testing.assert_allclose(float(db.symbols[name]), value, rtol=2e-14, atol=0)
        expected = trial.residuals(vectors[key])
        replay = type(trial)()
        bind_pressure(replay, ambient, db, volumes, params)
        residual = replay.residuals(vectors[key])
        np.testing.assert_allclose(residual, expected, rtol=0, atol=1e-8)
        for row, error in zip(objective, residual, strict=True):
            row[f"scaled_{key}"] = float(error)
            raw = float(error)*float(row["weight_denominator"])
            row[f"residual_{key}"] = raw
            obs = float(row["observation"])
            row[f"prediction_{key}"] = float(obs*np.exp(raw/(float(v.R)*float(row["T_K"])))) \
                if row["kind"].endswith(" activity") else obs+raw
        native_delta = restricted_ties(refit, db, trial.pair, trial.temperatures, trial.observed)
        delta_error = float(np.max(abs(replay.tangent.solve(params)-native_delta)))
        assert delta_error <= 2e-7
        results[key]["parity"] = {
            "max_scaled_residual_change_after_reload": float(np.max(abs(residual-expected))),
            "delta_max_abs_x_C": delta_error,
            "gamma_max_abs_x_C": replay.parent.verify_tangent(params, db),
            "inherited_activity": native_activity_check(db, replay.objective, params),
            "cementite_tangent": verify_cementite_residual(db, replay.objective, params),
        }
        errors = add_swartz_results(replay.objective, swartz, params, db)
        for row, error in zip(swartz, errors, strict=True):
            row[f"residual_{key}"] = float(error)
            row[f"prediction_{key}"] = float(row["obs"]*np.exp(error/(float(v.R)*row["T"])))
        ties = refit.solution_endpoints(db, [refit.FCC, refit.LIQ],
                                      sorted({float(r["T"]) for r in gamma}), P_REF,
                                      [float(r["x_observed"]) for r in gamma])
        for row in gamma:
            row[f"x_{key}"] = ties[float(row["T"])][row["phase"]]
        for scope, phases in assess.SCOPES.items():
            curves, result = (map_curves(refit, db, phases) if mapped is None
                              else mapped[key, scope].result())
            maps[scope][key] = curves
            results[key].setdefault("maps", {})[scope] = result
        invariants = review.identify_invariants({s: data["invariants"] for s, data in results[key]["maps"].items()})
        results[key]["invariants"] = invariants
        for node in invariants.values():
            if node is not None:
                root = review.isolated_invariant(replay.objective.model, node, params)
                np.testing.assert_allclose(root, node["T"], rtol=0, atol=.015)
        print(key, invariants["peritectic"], flush=True)

    parameters = {key: trial.full(free) for key, free in vectors.items()}
    held = assess.holdout_evidence(zpf, trial, parameters, databases)
    old_held = csv_rows(saved / "holdout-rows.csv")
    compare_rows(held, old_held, ("group", "file", "row", "phase", "T", "P", "x_obs"))
    np.testing.assert_allclose([r["x_baseline"] for r in held], [float(r["x_pressure"]) for r in old_held],
                               rtol=0, atol=2e-7)
    np.testing.assert_allclose([r["x_baseline"] for r in gamma], [float(r["prediction_new"]) for r in gamma],
                               rtol=0, atol=2e-7)
    for name, node in archive["pressure_invariants"].items():
        baseline = results["baseline"]["invariants"][name]
        assert (baseline is None) == (node is None)
        if node is not None:
            np.testing.assert_allclose(baseline["T"], node["T"], rtol=0, atol=.015)
            np.testing.assert_allclose([baseline["phase_x"][p] for p in node["phase_x"]],
                                       list(node["phase_x"].values()), rtol=0, atol=2e-7)
    external = []
    for i, (t, region) in enumerate(zip(solvus["conditions"]["T"], solvus["values"], strict=True), 1):
        obs, = [x for phase, _, (x,) in region if phase == refit.BCC]
        assert all(x is None for phase, _, (x,) in region if phase == CEMENTITE)
        external.append({"group": "Swartz 1969 external-buffer solvus", "T": t, "phase": refit.BCC,
                         "x_obs": obs, "row": i, **{
                             f"x_{key}": compound_root(trial.objective.model, refit.BCC, CEMENTITE, t, params)
                             for key, params in parameters.items()}})
    if benchmark is not None:
        from review_ferrite_benchmark import check_peritectic, populate_benchmark

        key = "gustafson"
        populate_benchmark(benchmark, trial, objective, swartz, held, gamma, external)
        results[key] = {"status": "not_optimized", "maps": {}}
        for scope in maps:
            maps[scope][key], results[key]["maps"][scope] = mapped[key, scope].result()
        results[key]["invariants"] = review.identify_invariants(
            {scope: data["invariants"] for scope, data in results[key]["maps"].items()}
        )
        results[key]["peritectic_max_mu_spread_J_per_mol_component"] = check_peritectic(
            benchmark, results[key]["invariants"]["peritectic"]
        )
        keys += (key,)
        review_delta.KEYS = keys
    endpoints = []
    for rows, role in ((held, "whole-source holdout"), (gamma, "same-source check"),
                       (external, "Swartz 1969 comparison")):
        for row in rows:
            obs = float(row.get("x_obs", row.get("x_observed")))
            endpoints.append({"source": row["group"], "role": role, "units": "mol%-points",
                              "T_K": row["T"], "phase": row["phase"], "x_observed": obs,
                              "source_row": row["row"], **{
                                  f"residual_{k}": None if row[f"x_{k}"] is None else float(row[f"x_{k}"])-obs
                                   for k in keys}})
    activity_comparisons = []
    for row in swartz:
        activity_comparisons.append(row | {f"scaled_{key}": None for key in keys})
    scores = source_metrics(objective + activity_comparisons, keys)
    checks = source_metrics(endpoints, keys, endpoints=True)
    for key in keys:
        errors = [r[f"residual_{key}"] for r in endpoints if r["role"] == "whole-source holdout"]
        available = [e for e in errors if e is not None]
        results[key]["holdout_RMSE_mol_pct"] = float(100*np.sqrt(np.mean(np.square(available))))
        results[key]["holdout_coverage"] = len(available)
    for name, rows in (
        ("objective-terms", objective), ("swartz-activities", swartz), ("prediction-checks", endpoints),
        ("source-metrics", scores), ("endpoint-metrics", checks), ("evaluated-peritectics", comparisons),
    ):
        write_csv(output / f"{name}.csv", rows)
    plot_evidence(output, assess, review_delta, databases, maps, objective, held, gamma, external,
                  comparisons, arrests, swartz, additional_markers)
    return {"arms": results, "source_scores": scores, "endpoint_checks": checks,
            "peritectic_comparisons": comparisons}


def save_figure(output, fig, name):
    from matplotlib import pyplot as plt

    fig.savefig(output / f"{name}.png", dpi=150)
    plt.close(fig)


def plot_evidence(output, assess, review_delta, dbs, maps, objective, held, gamma, external,
                  comparisons, arrests, swartz, additional_markers):
    markers = list(additional_markers)
    for row in objective:
        if row["kind"] == "reported composition endpoint":
            source = row["source"]
            host = "BCC_A2" if source.startswith("delta-") else "FCC_A1"
            markers.append((float(row["x_observed"]), float(row["T_K"]), [host, "LIQUID"],
                            source if host == "BCC_A2" else "old-gamma"))
    for row in held:
        markers.append((float(row["x_obs"]), float(row["T"]), row["pair"].split(" & "), "holdout"))
    review_delta.MARKERS["Swartz 1969"] = ("s", "#2a7272", "Swartz (1969) external-buffer solvus")
    for row in external:
        markers.append((row["x_obs"], row["T"], ["BCC_A2", CEMENTITE], "Swartz 1969"))
    for row in gamma:
        markers.append((float(row["x_observed"]), float(row["T"]), ["FCC_A1", "LIQUID"], row["group"]))
    for row in comparisons:
        markers.extend((x, row["T"], row["phase_x"], row["source"]) for x in row["phase_x"].values())
    for row in arrests:
        phases = ["BCC_A2", "FCC_A1"] + (["LIQUID"] if row["kind"].startswith("peritectic") else [])
        markers.append((row["x"], row["T"], phases, row["kind"]))
    for scope, curves in maps.items():
        review_delta.map_figure(assess, scope, dbs, curves, markers)

    fig, axes = assess.plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    for branch, (ax, error_ax) in zip(("alpha", "delta"), axes, strict=True):
        selected = [r for r in swartz if branch in r["group"]]
        for group in dict.fromkeys(r["group"] for r in selected):
            rows = sorted((r for r in selected if r["group"] == group), key=lambda r: r["x"])
            x = [1e6*r["x"] for r in rows]
            points = ax.scatter(x, [r["obs"] for r in rows], s=14, label=group if branch == "delta" else None)
            color, = points.get_facecolors()
            for key, style in review_delta.STYLES.items():
                if len(rows) > 1 and all(r.get(f"prediction_{key}") is not None for r in rows):
                    ax.plot(x, [r[f"prediction_{key}"] for r in rows], color=color, ls=style)
                error_ax.scatter([r["T"] for r in rows], [r[f"residual_{key}"] for r in rows],
                                 s=14, label=review_delta.LABELS[key])
        ax.set(xlabel="Dissolved carbon [atom ppm]", ylabel="Carbon activity", yscale="log",
               title=f"Swartz {branch} treatments (lines within treatments)")
        if branch == "delta":
            ax.legend(fontsize=8)
        error_ax.axhline(0, color=".6", lw=.7)
        error_ax.set(xlabel="Temperature [K]", ylabel="Activity residual [J/mol C]")
        handles, labels = error_ax.get_legend_handles_labels()
        unique = {label: handle for label, handle in zip(labels, handles, strict=True)}
        error_ax.legend(unique.values(), unique.keys(), fontsize=7)
    save_figure(output, fig, "swartz-activity")


def render_report(output, saved, results, scores, checks, comparisons):
    from base64 import b64encode
    from report import table

    def metric_table(rows):
        return table(["Source", "Role", "Units", "Rows", *LABELS.values()], [
            [r["source"], r["role"], r["units"], r["n"], *[
                (f'{r[f"RMSE_{key}"]:.5g} ({r[f"coverage_{key}"]}/{r["n"]})'
                 if r[f"RMSE_{key}"] is not None else "Unavailable") for key in ARMS]]
            for r in rows])

    def invariant_row(label, node):
        return [label, f'{node["T"]:.3f}', *[f'{100*node["phase_x"][phase]:.4f}'
                                            for phase in ("BCC_A2", "FCC_A1", "LIQUID")]]

    pressure_equations = (saved / "report.md").read_text().split("## Equations and scope", 1)[1]
    base, remainder = pressure_equations.split("```text\n", 1)[1].split("```", 1)
    pressure = remainder.split("## Next assessment change", 1)[0].strip()
    score_table = table(["Arm", "VBBS", "VFCS", "Q matched", "Q inherited", "Q Swartz δ", "Holdout RMSE [mol%-points]"],
                        [[LABELS[key], *[f'{r["coefficients"][n]:.6f}' for n in ("VBBS", "VFCS")],
                          f'{r["Q"]:.5f}', f'{r["Q_parent"]:.5f}', f'{r["Q_delta"]:.5f}',
                          f'{r["holdout_RMSE_mol_pct"]:.5f} ({r["holdout_coverage"]}/40)'] for key, r in results.items()])
    peritectic = table(["Arm or comparison", "T [K]", "δ [at.% C]", "γ [at.% C]", "Liquid [at.% C]"], [
        *[invariant_row(LABELS[k], r["invariants"]["peritectic"]) for k, r in results.items()],
        *[invariant_row(r["source"], r) for r in comparisons]])
    topology = table(["Arm", "Invariant", "T [K]", "Phase compositions [at.% C]"], [
        [LABELS[key], name, f'{node["T"]:.3f}' if node else "Unavailable",
         ", ".join(f"{p}: {100*x:.4f}" for p, x in node["phase_x"].items()) if node else "Unavailable"]
        for key, arm in results.items() for name, node in arm["invariants"].items()])
    largest_penalty = max((r for r in scores if r["role"] == "fit"),
                          key=lambda r: r["Q_bcc"] - r["Q_baseline"])
    baseline = results["baseline"]
    bcc = results["bcc"]
    both = results["bcc-fcc"]
    buckley = comparisons[0]
    temperature_gap = buckley["T"] - bcc["invariants"]["peritectic"]["T"]
    added_fcc_gain = bcc["Q"] - both["Q"]
    conclusion = (
        f"The BCC-only arm closes most of the peritectic temperature gap "
        f"({temperature_gap:.2f} K remains relative to Buckley) but raises the inherited "
        f"score by {bcc['Q_parent']-baseline['Q_parent']:.2f}. "
        f"The largest source penalty is {largest_penalty['source']} "
        f"(ΔQ = {largest_penalty['Q_bcc']-largest_penalty['Q_baseline']:.2f}; "
        f"RMSE rises from {largest_penalty['RMSE_baseline']:.0f} to "
        f"{largest_penalty['RMSE_bcc']:.0f} {largest_penalty['units']}). "
        f"The 40-endpoint holdout RMSE is {baseline['holdout_RMSE_mol_pct']:.4f} "
        f"for the baseline, {bcc['holdout_RMSE_mol_pct']:.4f} for BCC-only and "
        f"{both['holdout_RMSE_mol_pct']:.4f} mol%-points when both slopes are free. "
        f"Releasing the FCC slope recovers only {added_fcc_gain:.2f} in matched Q. "
        "Retain the pinned baseline as the comparison reference."
    )
    figures = "".join(f'<h3>{escape(path.stem)}</h3><img alt="{escape(path.stem)}" src="data:image/png;base64,'
                      f'{b64encode(path.read_bytes()).decode()}">' for path in sorted(output.glob("*.png")))
    (output / "report.html").write_text(f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><title>Fe–C · matched atmospheric energy fits</title>
<style>body{{font:16px system-ui;max-width:1250px;margin:2rem auto;padding:0 1rem}}
td,th{{padding:.28em .55em;border-bottom:1px solid #ddd;text-align:left}}
img{{max-width:100%}}pre{{background:#f4f5f7;padding:1rem;white-space:pre-wrap}}</style>
<h1>Fe–C · matched atmospheric energy fits</h1>
<p>Detached candidates from pinned joint-011-pressure. Phase diagrams and solved endpoints
use 101325 Pa; the 46 FCC Scheil and 21 liquid Ueda activity rows retain their
recorded pressures. Their fixed pressure contributions use the reloaded seed.
The Ueda shift cancels against the pure Fe liquid standard. All other model
terms are frozen, including pure Fe and graphite references, the detached
linear volume terms, cementite Cp and liquid pair exchange.</p>
<h2>Matched scores and peritectic</h2>{score_table}{peritectic}
<p>{escape(conclusion)}</p>
<p>The Buckley evaluation shares evidence with fitted Buckley endpoints.
All evaluated invariants have zero fitting weight. The same 587 reported
terms enter both fits; 16 missing-conjugate terms are replayed as an audit only.
The archived 40 endpoint holdouts retain zero weight. The 12 extra Buckley γ
endpoints are same-source checks, not a whole-source liquid-boundary holdout.
Measured Ruer–Goerens, Chicco–Thorpe and Benz–Elliott liquid boundaries are
scored as inherited training data. The archive has no verified independent
α activity source outside the fit or a whole-source liquid-boundary holdout.</p>
<h2>Exact equations and objective</h2><pre>{escape(base.strip())}</pre>
<pre>{escape(pressure)}</pre>
<p>VBBS is shared by both BCC temperature fields and changes the carbon insertion
entropy about 1050 K; VFCS does the same in FCC about 1250 K. Both have units
J/(mol C K). At fixed bulk carbon x, either release gives
ΔG = x Δs(T − T₀), ΔH = −x Δs T₀, ΔS = −x Δs, and ΔCp = 0.
The table and optimization.json specify the actual coefficients; all other
coefficients come from the pinned export. Baseline was evaluated without optimization.
Both fits used the same scaled SciPy trust-region reflective settings and
central-difference step in optimization.json; singular values describe local
sensitivity in the scaled coordinates.</p>
<p>In addition to the inherited weighted sum, add
Σ<sub>t=24,27,34</sub> [mean<sub>i in t</sub>(μ<sub>C,BCC</sub>(T<sub>t</sub>,x<sub>i</sub>)
− G<sub>graphite</sub>(T<sub>t</sub>) − RT<sub>t</sub> ln a<sub>t</sub>)
/ (500 √3 J/mol C)]². Equal treatment weights reuse the inherited activity
source scale without counting shared gas ratios per specimen or implying covariance
estimates. The Snoek calibration is shared across treatments and with Smith;
the high-temperature gas conversion uses the published activities because
the authors' extension of the constants is unrecovered. Bulk carbon, including
treatments 19 and 23, is excluded. Swartz's 89 α specimens and two external
buffer endpoints are zero-weight comparisons. External-buffer pressure is a
nominal index; those solvus predictions use 101325 Pa.</p>
<h2>Competing observables</h2>
<p>Source tables show physical-unit RMSE and available/total rows. Inspect
source-metrics.csv for the fitted Q subtotal by source, optimization.json for
the three treatment terms, and prediction-checks.csv for signed endpoint errors
(mole fraction). swartz-activities.csv retains specimen predictions. XML
structure, fixed-composition properties, native activities, tangents and replay
checks are recorded separately in the bundle.</p>
{metric_table(checks)}{metric_table(scores)}{topology}
<h2>Next assessment change</h2>
<p>The main issue is evidence for a single BCC insertion slope across α and δ:
the fitted δ improvements carry an inherited-observable penalty and the second
slope barely helps. First prioritize independent δ–liquid or δ–γ evidence.
Recover original Ruer–Klesper and Andrew–Binnie heating evidence and resolve
conflicting arrests before adding endpoints. With frozen Cp, unary references
and liquid terms, compare the peritectic temperature and all three endpoint
compositions against a withheld source, together with α activities, solid
solvi and liquid boundaries. Second, validate the methane reference and
foil-dependent intercepts in Dunn's primary α assays. Test the Swartz
treatment scale in a matched sweep only after independent evidence is available.
Revisit Cp only with calorimetry or same-phase enthalpy increments demonstrating
a curvature error.</p>
<h2>Diagrams and activity evidence</h2>{figures}</html>""")
