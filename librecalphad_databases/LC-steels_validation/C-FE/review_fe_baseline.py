"""Evaluate the detached Fe baseline swap at the exact frozen Fe–C objective."""

import argparse
from collections import defaultdict
from importlib.metadata import version
import json
from pathlib import Path
from shutil import copyfile
import sys
from types import SimpleNamespace
import xml.etree.ElementTree as ET

import numpy as np

from review_bcc_curvature import digest, map_curves, snapshot, write_csv, write_json


LABELS = {"old": "Archived Fe baseline", "new": "New Fe baseline · pinned occupancy"}


def bind_export(trial, database, params):
    """Rebind phase and unary-reference energies, leaving observations and scales alone."""
    from fit import R, zpf_inputs
    from fit_delta import DeltaTangents
    from liquid import Liquid, unary_expressions

    refit = trial.refit
    objective = trial.objective
    base = objective.model.base
    # Only these phase functions use the replaced Fe host. The archived base
    # evaluator also constructs an RK liquid, unused by this MQM objective.
    # Build the two native solid functions directly, using the same G/μ formulas
    # as the archived evaluator (without compiling the MQM internal variables).
    from pycalphad import Model, variables as v
    from symengine import Lambdify, Symbol

    x = Symbol("XCARBON")
    args = [v.T, x, *map(Symbol, refit.NAMES)]
    for phase in (refit.BCC, refit.FCC):
        model = Model(database, ["C", "FE", "VA"], phase, parameters=refit.NAMES)
        ratio = database.phases[phase].sublattices[1]
        y = x / (ratio * (1 - x))
        g = model.GM.xreplace({v.Y(phase, 0, "FE"): 1,
                              v.Y(phase, 1, "C"): y, v.Y(phase, 1, "VA"): 1-y})
        assert g.free_symbols.issubset(args)
        slope = g.diff(x)
        base.functions[phase] = Lambdify(args, [g, g+(1-x)*slope, g-x*slope], cse=True)

    trial.unary = unary_expressions(database)
    liquid = objective.model.liquid = Liquid("mqm", trial.unary)
    for problem, host in ((trial, refit.BCC), (trial.parent, refit.FCC)):
        # The archived delta builder is host-generic apart from its phase name.
        problem.tangent = DeltaTangents(SimpleNamespace(BCC=host, NAMES=refit.NAMES), database,
                                        problem.temperatures, problem.tangent.tangent.initial_x, liquid)

    fe_rows = [row for row in objective.activity if row["component"] == "FE"]
    if fe_rows:
        # Same reference convention as unary_target: pure liquid Fe at row T/P.
        assert all(row["phase"] == refit.LIQ for row in fe_rows)
        mu_ref = base.unary_fe(database, refit.LIQ, [r["T"] for r in fe_rows], [r["P"] for r in fe_rows])
        for row, mu in zip(fe_rows, mu_ref, strict=True):
            row.update(mu_ref=float(mu), target=float(mu + R*row["T"]*np.log(row["obs"])))
    browning = objective.browning
    old_reference = np.array([r["mu_ref"] for r in browning])
    t = np.array([r["T"] for r in browning])
    p = np.array([r["P"] for r in browning])
    pure_fe = base.unary_fe(database, refit.BCC, t, p)
    graphite = objective.model.evaluate(refit.GRA, t, 1, trial.parent.initial)[:, 0]
    for row, ref in zip(browning, .75*pure_fe + .25*graphite, strict=True):
        row["mu_ref"] = float(ref)
    entries = [entry for group in objective.zpf.values() for entry, _, _ in group]
    objective.zpf = zpf_inputs(database, entries, params)
    objective.verify_native_hyperplanes(params)
    return float(np.max(abs(old_reference - np.array([r["mu_ref"] for r in browning]))))


def compare_rows(actual, archived, fields):
    for row, saved in zip(actual, archived, strict=True):
        for field in fields:
            x, y = row[field], saved[field]
            if isinstance(x, (float, int)):
                np.testing.assert_allclose(x, float(y), rtol=0, atol=1e-12, err_msg=field)
            else:
                assert ("" if x is None else x) == y, (field, x, y)


def verify_frozen_export(control, candidate):
    """Ensure the all-fixed review does not silently compare a different binary."""
    def invariant_parts(xml):
        root = ET.parse(xml).getroot()
        preserved = []
        for node in root:
            name = node.get("id")
            if node.tag == "Expr" and name in {"GBCCFE", "GFCCFE", "GHSERFE", "GLIQFE"}:
                continue
            if node.tag == "Phase" and name in {"BCC_A2", "FCC_A1"}:
                model = node.find("Model")
                preserved.append((name, model.get("type"), [
                    (s.get("ratio"), [c.get("refid") for c in s.findall("Constituent")])
                    for s in model.findall("ConstituentArray/Site")
                ]))
                for record in node.findall("Parameter[@type='L']"):
                    preserved.append(ET.canonicalize(ET.tostring(record, encoding="unicode"), strip_text=True))
                for record in node.findall("Parameter[@type='G']"):
                    sites = [[c.get("refid") for c in s] for s in record.findall("ConstituentArray/Site")]
                    if sites == [["FE"], ["C"]]:
                        # Both exports use the same occupied host symbol;
                        # the rest of this expression is the frozen insertion.
                        insertion = "".join(record.text.split())
                        host = "GBCCFE" if name == "BCC_A2" else "GFCCFE"
                        insertion = insertion.replace(f"(1.0*{host})+", f"{host}+")
                        preserved.append((name, "FE:C", insertion))
                continue
            if node.tag == "Phase" and name == "LIQUID":
                for record in node.findall("Parameter[@type='MQMG']"):
                    sites = [[c.get("refid") for c in s] for s in record.findall("ConstituentArray/Site")]
                    if sites == [["FE"], ["VA"]]:
                        # Preserve the Fe endmember identity, stoichiometry and
                        # interval bounds while allowing its energy to change.
                        record.text = None
                        for interval in record.findall("Interval"):
                            interval.text = None
            preserved.append(ET.canonicalize(ET.tostring(node, encoding="unicode"), strip_text=True))
        return preserved

    if invariant_parts(control) != invariant_parts(candidate):
        raise ValueError("Candidate changed the pinned layouts or out-of-scope XML records")


def endpoint_metrics(rows, field):
    groups = defaultdict(list)
    for row in rows:
        groups[row["group"]].append(row[field])
    metrics = {}
    for source, errors in groups.items():
        available = [e for e in errors if e is not None]
        metrics[source] = {"n": len(errors), "covered": len(available),
                           "RMSE_mol_pct": float(100*np.sqrt(np.mean(np.square(available)))) if available else None}
    return metrics


def activity_residuals(output, old, new, assess):
    """Compare source-level log-activity residuals in their original energy units."""
    activities = defaultdict(lambda: {"old": [], "new": []})
    for before, after in zip(old, new, strict=True):
        if before["observation_units"] == "activity":
            group = activities[before["source"]]
            group["old"].append(before["old"])
            group["new"].append(after["new"])
    rows = [{"source": source, "n": len(values["old"]), **{
        f"{key}_RMSE_J_per_mol_component": float(np.sqrt(np.mean(np.square(value))))
        for key, value in values.items()}} for source, values in activities.items()]
    write_csv(output / "activity-source-RMSE.csv", rows)
    fig, ax = assess.plt.subplots(figsize=(10, max(4, .38*len(rows))), layout="constrained")
    for key in LABELS:
        ax.scatter([r[f"{key}_RMSE_J_per_mol_component"] for r in rows], range(len(rows)),
                   color=assess.COLORS[key], label=LABELS[key])
    ax.set(yticks=range(len(rows)), yticklabels=[r["source"] for r in rows],
           xlabel="Activity residual RMSE [J/mol component]", title="Retained activity measurements")
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=.2)
    ax.legend()
    assess.save_figure(fig, "activity-residuals")


def run(parent, candidate, output, transfer=None):
    # The export is staged separately; the completed review owns its own copy.
    output.mkdir()
    marker = output / ".incomplete"
    marker.touch()
    inputs = output / "inputs"
    snapshot(parent, inputs / "joint-008-bcc-curvature")
    parent = inputs / "joint-008-bcc-curvature"
    for name in ("review_fe_baseline.py", "report_fe_baseline.py", "review_bcc_curvature.py"):
        copyfile(Path(__file__).with_name(name), inputs / name)
    copyfile(candidate, output / "Fe-C.xml")
    assert digest(candidate) == digest(output / "Fe-C.xml")
    verify_frozen_export(parent / "Fe-C-zero.xml", output / "Fe-C.xml")
    if transfer is not None:
        transfer_copy = inputs / "fe-baseline-transfer"
        snapshot(transfer, transfer_copy)
        if digest(transfer_copy / candidate.name) != digest(output / "Fe-C.xml"):
            raise ValueError("Candidate XML does not match the verified transfer bundle")
    archive = parent / "inputs/joint-007-delta"
    sys.path.insert(0, str(archive))
    from evaluate_mqm import engines
    from fit_delta import Trial, documents, restricted_ties, verify_parent, vector
    from fit_mqm import csv_rows
    from report_delta import EQUATIONS as DELTA_EQUATIONS
    from report_mqm import PAIR_EQUATIONS
    import review_delta

    verify_parent()
    refit, assess, review = engines()
    from report import EQUATIONS as BASE_EQUATIONS

    review.RUN = output
    assess.MATCHED = review_delta.LABELS = LABELS
    assess.KEYS = review_delta.KEYS = tuple(LABELS)
    assess.STYLES = review_delta.STYLES = {"old": "--", "new": "-"}
    assess.COLORS = review_delta.COLORS = {"old": "#535e64", "new": "#235e91"}
    assess.write_rows = review_delta.write_rows = lambda name, rows: write_csv(output / name, rows)
    docs = documents()
    peritectics, arrests = review_delta.comparisons(refit, docs)
    zpf = csv_rows(refit.PARENT / "zpf.csv")
    gamma = [r | {"role": "same-source check", "sigma_effective": None}
             for group in ("gamma-liquidus-added", "gamma-solidus")
             for r in review_delta.endpoints(group, docs[group], refit.FCC, refit.LIQ)]
    comp = csv_rows(parent / "zero-training-composition.csv")
    compare_rows(gamma, csv_rows(parent / "zero-gamma-checks.csv"),
                 ("group", "file", "row", "phase", "T", "P", "x_observed", "sigma_effective"))
    assert len(gamma) == 12 and not ({(r["T"], r["phase"], r["x_observed"]) for r in gamma}
                                    & {(float(r["T"]), r["phase"], float(r["x_observed"])) for r in comp})
    markers = [(float(r["x_obs"]), float(r["T"]), r["pair"].split(" & "),
                "holdout" if r["role"] == "holdout" else "solvus-fit")
               for r in zpf if r["x_obs"] and r["role"] in ("holdout", "zpf") and refit.LIQ not in r["pair"]]
    for rows, host, label in ((comp[:71], refit.FCC, "old-gamma"), (comp[71:], refit.BCC, None),
                              (gamma, refit.FCC, None)):
        markers.extend((float(r["x_observed"]), float(r["T"]), [host, refit.LIQ], label or r["group"])
                       for r in rows)
    markers.extend((x, r["T"], r["phase_x"], r["source"]) for r in peritectics for x in r["phase_x"].values())
    for r in arrests:
        phases = [refit.BCC, refit.FCC]
        if r["kind"].startswith("peritectic"):
            phases.append(refit.LIQ)
        markers.append((r["x"], r["T"], phases, r["kind"]))

    control = json.loads((parent / "results.json").read_text())["zero"]
    databases = {key: refit.Database(str(path)) for key, path in
                 (("old", parent / "Fe-C-zero.xml"), ("new", output / "Fe-C.xml"))}
    from librecalphad_databases.validation import check_integrity

    # The generic scanner cannot distinguish the two frozen MQMX pair
    # records. Their full XML records are checked for equality above.
    inherited_mqmx = "('LIQUID', (('C', 'FE'), ('VA', 'VA')), 'MQMX', None, ''): 2 duplicate parameter records"
    integrity = {key: check_integrity(db) for key, db in databases.items()}
    for key, issues in integrity.items():
        unexpected = [issue for issue in issues if issue != inherited_mqmx]
        if unexpected:
            raise ValueError(f"{LABELS[key]} failed database integrity: {', '.join(unexpected)}")
    maps = {scope: {} for scope in assess.SCOPES}
    results = {}
    retained_by_arm = {}
    for key, db in databases.items():
        print(f"Scoring {LABELS[key]}", flush=True)
        trial = Trial()
        free = vector(trial, control)
        params = trial.full(free)
        # Both arms use the archived coefficient vector. The parameterized
        # objective and the native XML share it up to XML decimal rounding.
        for name, value in control["coefficients"].items():
            np.testing.assert_allclose(float(db.symbols[name]), value, atol=0., rtol=2e-14)
        ref_delta = bind_export(trial, db, params)
        residuals = trial.residuals(free)
        assert residuals.size == 603 and np.isfinite(residuals).all()
        scores = trial.scores(free)
        q = float(residuals @ residuals)
        np.testing.assert_allclose(sum(scores.values()), q, rtol=0, atol=1e-10)
        if key == "old":
            replay = np.array([float(r["scaled_residual"]) for r in csv_rows(parent / "zero-objective-terms.csv")])
            np.testing.assert_allclose(residuals, replay, rtol=0, atol=1e-8)
            np.testing.assert_allclose(q, control["Q"], rtol=0, atol=2e-8)
        predictions = np.r_[trial.parent.composition(params), trial.delta(params)]
        scales = np.r_[trial.parent.scales, trial.scales]
        compare_rows(trial.parent.rows + trial.rows, comp, ("file", "phase", "row", "T", "x_observed"))
        np.testing.assert_array_equal(scales, [float(r["sigma_effective"]) for r in comp])
        for r, x in zip(comp, predictions, strict=True):
            r[f"prediction_{key}"] = float(x)
            r[f"residual_{key}"] = float(x) - float(r["x_observed"])

        ties = refit.solution_endpoints(db, [refit.FCC, refit.LIQ], sorted({r["T"] for r in gamma}),
                                       refit.P, [r["x_observed"] for r in gamma])
        for r in gamma:
            x = ties[r["T"]][r["phase"]]
            r[f"prediction_{key}"] = x
            r[f"residual_{key}"] = None if x is None else x - r["x_observed"]
        # Defer the holdout write to add signed residuals before persisting it.
        assess.write_rows = lambda name, rows: (write_csv(output / f"{key}-{name}", rows)
                                                if name != "holdout-rows.csv" else None)
        held = assess.holdout_evidence(zpf, trial, {key: params}, {key: db})
        retained = assess.retained_evidence(trial.parent, {key: params})
        retained_by_arm[key] = retained
        compare_rows(held, csv_rows(parent / "zero-holdout-rows.csv"),
                     ("group", "file", "row", "phase", "T", "x_obs"))
        compare_rows(retained, csv_rows(parent / "zero-retained-rows.csv"),
                     ("source", "file", "row", "phase", "T", "P", "kind", "x_observed", "observation", "sigma"))
        for row in held:
            row["residual_xC"] = float(row[f"x_{key}"]) - float(row["x_obs"])
        write_csv(output / f"{key}-holdout-rows.csv", held)
        if key == "old":
            for rows, filename, actual, saved in (
                (held, "holdout-rows", "x_old", "x_zero"),
                (retained, "retained-rows", "old", "zero"),
                (gamma, "gamma-checks", "prediction_old", "prediction"),
                (comp, "training-composition", "prediction_old", "prediction"),
            ):
                archived = csv_rows(parent / f"zero-{filename}.csv")
                np.testing.assert_allclose([row[actual] for row in rows],
                                           [float(row[saved]) for row in archived], atol=1e-8, rtol=0)
        descriptors = retained + comp
        null_conjugate = np.array([r.get("kind") == "ESPEI ZPF" and r["x_observed"] is None
                                   for r in descriptors])
        assert null_conjugate.sum() == 16
        excluded_q = float(residuals[null_conjugate] @ residuals[null_conjugate])
        by_source = defaultdict(float)
        for r, residual, missing in zip(descriptors, residuals, null_conjugate, strict=True):
            if not missing:
                by_source[r.get("source", r.get("group"))] += float(residual**2)
        write_csv(output / f"{key}-objective-terms.csv", [
            {"term": i, "file": r["file"], "source_row": r["row"], "phase": r["phase"],
             "T_K": r["T"], "kind": r.get("kind", "reported composition endpoint"),
             "weight_denominator": r.get("sigma", r.get("sigma_effective")),
             "scored_reported_only": not missing, "scaled_residual": float(e)}
            for i, (r, e, missing) in enumerate(zip(descriptors, residuals, null_conjugate, strict=True), 1)
        ])
        errors = [r["residual_xC"] for r in held]
        map_evidence = {}
        print(key, "reported-only Q", q-excluded_q, "historical Q", q, flush=True)
        for scope, phases in assess.SCOPES.items():
            maps[scope][key], map_evidence[scope] = map_curves(refit, db, phases)
        invariants = review.identify_invariants({s: r["invariants"] for s, r in map_evidence.items()})
        roots = {name: review.isolated_invariant(trial.objective.model, row, params)
                 for name, row in invariants.items() if row is not None}
        for name, root in roots.items():
            np.testing.assert_allclose(root, invariants[name]["T"], rtol=0, atol=.015)
        native_delta = restricted_ties(refit, db, trial.pair, trial.temperatures, trial.observed)
        delta_error = trial.tangent.solve(params) - native_delta
        np.testing.assert_allclose(delta_error, 0, rtol=0, atol=2e-7)
        results[key] = {"Q": q, "scores": scores, "Q_reported_only": q-excluded_q,
                        "scores_reported_only": scores | {"retained_zpf": scores["retained_zpf"]-excluded_q},
                        "reported_only_Q_by_source": dict(by_source),
                        "coefficients": control["coefficients"],
                        "holdout_RMSE_mol_pct": float(100*np.sqrt(np.mean(np.square(errors)))),
                        "endpoint_RMSE_by_source": {
                            "training": endpoint_metrics(comp, f"residual_{key}"),
                            "holdouts": endpoint_metrics(held, "residual_xC"),
                            "gamma_checks": endpoint_metrics(gamma, f"residual_{key}"),
                        },
                        "map_evidence": map_evidence, "invariants": invariants, "independent_root_K": roots,
                        "max_browning_reference_change_J_per_mol_atoms": ref_delta,
                        "delta_native_max_abs_xC": float(np.max(abs(delta_error))),
                        "gamma_native_max_abs_xC": trial.parent.verify_tangent(params, db)}
        if key == "old":
            results[key]["objective_replay_max_abs_term_error"] = float(np.max(abs(residuals-replay)))
            results[key]["historical_draw_replay"] = json.loads((parent / "rescored-draws.json").read_text())
            for name, node in control["invariants"].items():
                if node is not None:
                    np.testing.assert_allclose(invariants[name]["T"], node["T"], atol=.015, rtol=0)
        print(key, q, roots, flush=True)

    write_csv(output / "training-composition.csv", comp)
    write_csv(output / "gamma-checks.csv", gamma)
    for scope, curves in maps.items():
        review_delta.map_figure(assess, scope, databases | {"baseline": databases["old"]}, curves, markers)
    review_delta.composition_charts(assess, refit, databases, comp[:71], comp[71:], gamma)
    activity_residuals(output, retained_by_arm["old"], retained_by_arm["new"], assess)
    assess.write_rows = lambda name, rows: write_csv(output / name, rows)
    eutectics, _ = assess.read_eutectic_comparisons(results)
    assess.chart_arrests(eutectics)
    means = json.loads((archive / "review.json").read_text())["eutectic_means_K"]
    write_json(output / "results.json", results)
    write_json(output / "settings.json", {"optimized": False, "pressure_Pa": refit.P,
                                          "integrity_scan": integrity,
                                          "candidate_sha256": digest(output / "Fe-C.xml"),
                                          "transfer_manifest_sha256": digest(transfer_copy / "manifest.json")
                                          if transfer is not None else None,
                                          "versions": {pkg: version(pkg) for pkg in
                                                       ("pycalphad", "pycalphad-xml", "espei", "numpy", "scipy")}})
    start, end = BASE_EQUATIONS.index("  G_liq ="), BASE_EQUATIONS.index("  G_cem =")
    pair = PAIR_EQUATIONS[PAIR_EQUATIONS.index("  Pair MQM:"):PAIR_EQUATIONS.index("  Direct FCC")]
    pair = pair.replace(" In RK those identifiers are the familiar interaction coefficients.", "")
    equations = (BASE_EQUATIONS[:start].replace(
        "g_Fe,φ^LC is the effective unary from the archived LC-steels-thermo.xml, including\n  its native terms.",
        "g_Fe,φ^LC denotes the complete occupied Fe Gibbs energy for the selected baseline.")
        + "  G0 = (1−x) g0_Fe(T) + x g0_C(T), using complete effective unary liquids.\n"
          "  Gid = RT[x ln x + (1−x) ln(1−x)].\n" + pair + "\n" + BASE_EQUATIONS[end:]
        .replace("solution–solution ties", "retained BCC–FCC ties")
        .replace("solid and liquid L", "solid L")
        .replace("VBBS, VFCS and VL0S", "VBBS and VFCS")
        .replace("This approximate missing-endpoint score is not a composition error.",
                 "These 16 approximate terms are included only in the historical audit.") + DELTA_EQUATIONS)
    from report_fe_baseline import report

    report(output, results, equations, peritectics, means)
    files = {p.relative_to(output).as_posix(): {"sha256": digest(p)} for p in sorted(output.rglob("*"))
             if p.is_file() and p != marker}
    write_json(output / "manifest.json", {"completion_status": "complete", "installed": False,
                                          "assessment_status": "detached fixed-coefficient baseline swap",
                                          "parent_manifest_sha256": digest(parent / "manifest.json"), "files": files})
    marker.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent", type=Path, required=True, help="Completed joint-008-bcc-curvature bundle")
    parser.add_argument("--candidate", type=Path, required=True, help="Detached pinned-occupancy Fe–C XML")
    parser.add_argument("--transfer", type=Path, help="Optional completed transfer bundle to verify and snapshot")
    parser.add_argument("--output", type=Path, required=True, help="New review directory")
    arguments = parser.parse_args()
    run(arguments.parent.resolve(), arguments.candidate.resolve(), arguments.output.resolve(),
        arguments.transfer.resolve() if arguments.transfer else None)
