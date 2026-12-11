"""Endpoint and matched-score review for the Lobo–Geiger weight sweep."""

from base64 import b64encode
from html import escape

import numpy as np
from pycalphad import Workspace, variables as v

from fit_pressure import CEMENTITE, COMPONENTS, GRAPHITE, LIQUID, P_REF, SOLIDS
from report_atmospheric import save_figure


BCC, FCC = SOLIDS
PAIR_NAMES = {GRAPHITE: "Ferrite–graphite", CEMENTITE: "Ferrite–cementite", FCC: "Ferrite–austenite"}


def wt_ppm(x):
    return 1e6 * x * 12.011 / (x * 12.011 + (1-x) * 55.845)


def solvus_evidence(observations, trial, databases, vectors, results):
    from report import compound_root

    endpoints, curves = [], []
    model = trial.objective.model
    alpha_gamma = [row for row in observations if row["partner"] == FCC]
    for key, db in databases.items():
        params = trial.full(vectors[key])
        ties = trial.refit.solution_endpoints(
            db, [BCC, FCC], sorted({row["T_K"] for row in alpha_gamma}), P_REF,
            [row["x_observed"] for row in alpha_gamma],
        )
        errors = []
        for row in observations:
            t, partner, observed = row["T_K"], row["partner"], row["x_observed"]
            if partner == FCC:
                predicted = ties[t][row["phase"]]
            else:
                predicted = compound_root(model, BCC, partner, t, params)
                native = Workspace(db, COMPONENTS, [BCC, partner], {
                    v.T: t, v.P: P_REF, v.N: 1., v.X("C"): .005,
                }).get(v.X(BCC, "C"))
                np.testing.assert_allclose(predicted, native, rtol=0, atol=2e-7)
                errors.append(abs(float(native) - predicted))
            ppm = None if predicted is None else wt_ppm(predicted)
            observed_ppm = wt_ppm(observed)
            endpoints.append(row | {"arm": key, "x_predicted": predicted, "C_observed_wt_ppm": observed_ppm,
                                    "C_predicted_wt_ppm": ppm,
                                    "error_wt_ppm": None if ppm is None else ppm-observed_ppm,
                                    "relative_error": None if ppm is None else ppm/observed_ppm-1})
        results[key]["parity"]["ferrite_compound_max_abs_x_C"] = max(errors)

        node = results[key]["invariants"]["peritectic"]
        mu = [Workspace(db, COMPONENTS, [phase], {
            v.T: node["T"], v.P: P_REF, v.N: 1., v.X("C"): x,
        }).get(v.MU("C"), v.MU("FE")) for phase, x in node["phase_x"].items()]
        spread = np.ptp(mu, axis=0)
        np.testing.assert_allclose(spread, 0., rtol=0, atol=1e-3)
        results[key]["parity"]["peritectic_max_mu_spread_J_per_mol_component"] = float(max(spread))

        for partner in (GRAPHITE, CEMENTITE):
            times = [row["T_K"] for row in observations if row["partner"] == partner]
            for t in np.linspace(min(times), max(times), 100):
                x = compound_root(model, BCC, partner, t, params)
                curves.append({"arm": key, "partner": partner, "T_K": t,
                               "C_predicted_wt_ppm": wt_ppm(x) if np.isfinite(x) else None})
    return endpoints, curves


def plot_solvi(output, endpoints, curves, labels, styles, releases, weights):
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), layout="constrained")
    for row_axes, (release, coefficients) in zip(axes, releases.items(), strict=True):
        keys = ["baseline", *(f"{release}-{weight}" for weight in weights)]
        for ax, partner in zip(row_axes, (GRAPHITE, CEMENTITE), strict=True):
            for key in keys:
                rows = [row for row in curves if row["arm"] == key and row["partner"] == partner]
                ax.plot([r["T_K"]-273.15 for r in rows], [r["C_predicted_wt_ppm"] for r in rows],
                        ls=styles[key], label=labels[key])
            for source, marker in (("Hasebe", "o"), ("Smith", "D"), ("Lobo–Geiger", "^")):
                rows = [row for row in endpoints
                        if row["arm"] == "baseline" and row["partner"] == partner and row["source"] == source]
                if rows:
                    ax.scatter([r["T_K"]-273.15 for r in rows], [r["C_observed_wt_ppm"] for r in rows],
                               marker=marker, s=24, label=source, zorder=4)
            ax.set(title=f"{PAIR_NAMES[partner]} · {' + '.join(coefficients)} free",
                   xlabel="Temperature [°C]", ylabel="Ferrite carbon [wt ppm]", yscale="log")
            ax.grid(alpha=.2)
            ax.legend(fontsize=7)
    fig.suptitle("Pair-restricted ferrite solvi at 101325 Pa")
    save_figure(output, fig, "ferrite-solvi")


def render_report(output, saved, results, scores, checks, peritectics, endpoints, labels):
    from report import table

    def metric_table(rows):
        return table(["Source", "Role", "Units", "Rows", *labels.values()], [
            [r["source"], r["role"], r["units"], r["n"], *[
                (f'{r[f"RMSE_{key}"]:.5g} ({r[f"coverage_{key}"]}/{r["n"]})'
                 if r[f"RMSE_{key}"] is not None else "Unavailable") for key in labels]]
            for r in rows])

    def invariant_row(label, node):
        return [label, f'{node["T"]:.3f}', *[f'{100*node["phase_x"][p]:.4f}' for p in (BCC, FCC, LIQUID)]]

    def ferrite_error(key, source, partner=GRAPHITE):
        values = [r["relative_error"] for r in endpoints
                  if r["arm"] == key and r["source"] == source and r["partner"] == partner]
        return 100 * float(np.sqrt(np.mean(np.square(values))))

    lobo = next(r for r in scores if r["source"] == "BCC Lobo–Geiger")
    hasebe = next(r for r in scores if r["source"] == "BCC–graphite Hasebe")
    smith = {r["arm"]: r for r in endpoints if r["source"] == "Smith"}
    fitted = [k for k in labels if k != "baseline"]
    best_graphite = min(fitted, key=lambda k: ferrite_error(k, "Hasebe"))
    best_tie = min(fitted, key=lambda k: abs(results[k]["invariants"]["peritectic"]["T"] - peritectics[0]["T"]))
    endpoints_by_arm = {key: [r for r in endpoints if r["arm"] == key] for key in labels}
    pair = ("offset-slope-full", "offset-slope-half")
    weight_assessment = (
        f"In the offset-plus-slope comparison, halving the Lobo weight changes Hasebe "
        f"graphite-solvus relative RMSE from {ferrite_error(pair[0], 'Hasebe'):.2f}% "
        f"to {ferrite_error(pair[1], 'Hasebe'):.2f}% and Lobo activity RMSE from "
        f"{lobo['RMSE_'+pair[0]]/1000:.3f} to {lobo['RMSE_'+pair[1]]/1000:.3f} kJ/mol C. "
        f"The lowest Hasebe solvus error among the fits is {ferrite_error(best_graphite, 'Hasebe'):.1f}% "
        f"({labels[best_graphite]}), versus {ferrite_error('baseline', 'Hasebe'):.1f}% for the pinned baseline. "
        f"The closest fitted peritectic temperature is {results[best_tie]['invariants']['peritectic']['T']:.2f} K "
        f"({labels[best_tie]}); the three compositions are scored alongside temperature below."
    )
    score_table = table(
        ["Arm", "VBBH [J/mol C]", "VBBS [J/(mol C K)]", "Q at arm weight", "Q at full weight",
         "Inherited Q at full weight", "Swartz δ Q",
         "Lobo activity RMSE [kJ/mol C]", "Hasebe graphite tangent RMSE [J/mol atoms]",
         "Hasebe graphite relative RMSE [%]", "Lobo saturation relative RMSE [%]",
         "Smith [wt ppm]", "40 holdouts [mol%-point RMSE]"],
        [[labels[k], f'{r["coefficients"]["VBBH"]:.3f}', f'{r["coefficients"]["VBBS"]:.5f}',
          f'{r["Q_optimized"]:.3f}', f'{r["Q"]:.3f}', f'{r["Q_parent"]:.3f}', f'{r["Q_delta"]:.3f}',
          f'{lobo[f"RMSE_{k}"]/1000:.3f}',
          f'{hasebe[f"RMSE_{k}"]:.1f}', f'{ferrite_error(k, "Hasebe"):.2f}',
          f'{ferrite_error(k, "Lobo–Geiger"):.2f}', f'{smith[k]["C_predicted_wt_ppm"]:.2f}',
          f'{r["holdout_RMSE_mol_pct"]:.5f} ({r["holdout_coverage"]}/40)'] for k, r in results.items()],
    )
    invariant_table = table(["Arm or comparison", "T [K]", "δ [at.% C]", "γ [at.% C]", "Liquid [at.% C]"], [
        *[invariant_row(labels[k], r["invariants"]["peritectic"]) for k, r in results.items()],
        *[invariant_row(r["source"], r) for r in peritectics],
    ])
    topology = table(["Arm", "Invariant", "T [K]", "Phase compositions [at.% C]"], [
        [labels[k], name, f'{node["T"]:.3f}' if node else "Unavailable",
         ", ".join(f"{p}: {100*x:.4f}" for p, x in node["phase_x"].items()) if node else "Unavailable"]
        for k, r in results.items() for name, node in r["invariants"].items()
    ])
    saturation = table(["Source", "Evidence role", "Partner", "Temperature [°C]", "Phase", "Observed [wt ppm]",
                        *labels.values()], [
        [r["source"], r["role"], PAIR_NAMES[r["partner"]], f'{r["T_K"]-273.15:g}', r["phase"],
         f'{r["C_observed_wt_ppm"]:.2f}',
         *[(f'{p["C_predicted_wt_ppm"]:.2f} ({100*p["relative_error"]:+.1f}%)'
            if p["C_predicted_wt_ppm"] is not None else "Unavailable")
           for p in predictions]]
        for r, *predictions in zip(endpoints_by_arm["baseline"], *endpoints_by_arm.values(), strict=True)
    ])
    equations = (saved / "report.md").read_text().split("## Equations and scope", 1)[1]
    base, remainder = equations.split("```text\n", 1)[1].split("```", 1)
    pressure = remainder.split("## Next assessment change", 1)[0].strip()
    figures = "".join(f'<h3>{escape(p.stem)}</h3><img alt="{escape(p.stem)}" src="data:image/png;base64,'
                      f'{b64encode(p.read_bytes()).decode()}">' for p in sorted(output.glob("*.png")))
    (output / "report.html").write_text(f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><title>Fe–C · Lobo–Geiger weight sensitivity</title>
<style>body{{font:16px system-ui;max-width:1450px;margin:2rem auto;padding:0 1rem}}
.scroll{{overflow-x:auto}}td,th{{padding:.28em .5em;border-bottom:1px solid #ddd;text-align:left}}
img{{max-width:100%}}pre{{background:#f4f5f7;padding:1rem;white-space:pre-wrap}}</style>
<h1>Fe–C · Lobo–Geiger weight sensitivity</h1>
<p>Detached candidates from pinned joint-011-pressure. The four weights are tested
from the same starting coefficients in each parameter release. The pinned
baseline is evaluated without optimization. Liquid exchange, pure Fe and
graphite references, pressure work and cementite Cp are fixed.</p>
<p>{escape(weight_assessment)}</p>
<h2>Matched scores and peritectic</h2>{score_table}{invariant_table}
<p>Only Q at full weight is comparable across rows as a single objective.
The weight multipliers are sensitivity settings, not measurement uncertainties.
Per-source errors are unweighted physical residuals. The Buckley evaluated
tie shares evidence with fitted Buckley endpoints.</p>
<h2>Exact equations and objective</h2><pre>{escape(base.strip())}</pre><pre>{escape(pressure)}</pre>
<p>I<sub>BCC</sub> = VBBH + VBBS(T − 1050 K). For a change ΔVBBH and ΔVBBS at fixed
atomic carbon fraction x, ΔG = x[ΔVBBH + ΔVBBS(T − 1050 K)], ΔH =
x[ΔVBBH − 1050 K ΔVBBS], ΔS = −x ΔVBBS, and ΔCp = 0. The same insertion
law applies to α and δ ferrite. All other coefficients come from the pinned
XML. Affine shifts and engine parity after XML reload were checked.</p>
<p>For the 587 inherited reported terms with residuals and denominators defined above,
Q(w) = Σ<sub>i</sub> w<sub>i</sub>(r<sub>i</sub>/σ<sub>i</sub>)² +
Σ<sub>t=24,27,34</sub>[mean<sub>i in t</sub>(μ<sub>C,BCC</sub> − G<sub>graphite</sub> −
RT ln a<sub>t</sub>)/(500√3 J/mol C)]². The weight w<sub>i</sub> is
1, 0.5, 0.25 or 0 for the 29 Lobo ferrite activity rows
(682–848 °C, original σ = 500√29 J/mol C), and 1 for all other reported
terms. A zero multiplier excludes Lobo activity from optimization but
retains all its predictions. The three Swartz δ treatment terms are
unchanged. Optimization uses scaled SciPy trust-region reflective least
squares and central differences as recorded in optimization.json.
The 16 missing-conjugate terms are audit-only. The 46 Scheil and 21 Ueda
activity rows retain their pressures. All diagrams and solvus evaluations use 101325 Pa.</p>
<h2>Ferrite solvus and α/γ endpoint checks</h2>
<p>Predictions in wt ppm with signed relative errors in parentheses. Hasebe’s
observations are inherited fitting evidence. Smith’s Fig. 6 estimate
(37.5 wt ppm at 619 °C) and both Lobo gas-imposed saturation points have zero
fit weight throughout. Lobo’s saturation shares the activity calibration,
and Smith’s run pressure is unreported; the nominal-pressure comparison
does not establish its apparatus pressure. No diffusivities are scored.</p>
{saturation}
<h2>Competing observables and topology</h2>
<p>The 40 archived whole-source endpoints, 12 same-source Buckley γ endpoints,
89 Swartz α observations and two external-buffer endpoints retain zero weight.
The held endpoint set includes Heumann, Smith (1959) and Swartz (1967). Lobo
activity is an entire-source holdout only in the zero-weight arms; no
independent liquid-boundary holdout was verified.</p>
{metric_table(checks)}{metric_table(scores)}{topology}
<h2>Next assessment change</h2>
<p>Prioritize independent graphite- and gas-buffered ferrite measurements in the
682–702 °C overlap region before adopting a permanent Lobo weight. Compare
the same sources against graphite-solubility error, the ferrite–cementite
and α/γ endpoints and the peritectic’s four coordinates. Audit Dunn’s gas
reference and foil correction for an independent activity check, and recover
an independent δ–γ or δ–liquid tie series for the shared BCC slope. Retain
the reviewed heat capacities unless independent calorimetry or same-phase
enthalpy increments identify a curvature error.</p>
<h2>Diagrams, solvi and activity evidence</h2>{figures}</html>""")
