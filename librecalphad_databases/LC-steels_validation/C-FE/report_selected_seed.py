"""Standalone atmospheric assessment of the fixed joint-013 Fe–C export."""

from base64 import b64encode
import csv
from html import escape
import json

import numpy as np

from fit_pressure import GRAPHITE, LIQUID, SOLIDS
from report_atmospheric import source_metrics
from report_ferrite_sources import metrics
from review_bcc_curvature import write_csv


BCC, FCC = SOLIDS
BOUNDARIES = {"ESPEI ZPF", "Observed tangent", "reported composition endpoint"}
FIGURES = {
    "phase-graphite": "Graphite allowed · cementite excluded",
    "phase-cementite": "Cementite branch · graphite suppressed",
    "phase-all": "Unrestricted · all five matched condensed phases",
    "swartz-activity": "Swartz α and δ carbon activities and residuals",
    "new-ferrite-activities": "Smith ferrite uptake and conditional Darken–Ryba mass gain",
}


def render_report(output, control, selected_xml, reference, evidence, activities, solvi, labels, provenance):
    from report import table

    arms = evidence["arms"]
    with (output / "objective-terms.csv").open(newline="") as stream:
        objective = list(csv.DictReader(stream))
    fitted = [r for r in objective if r["role"] == "fit"]
    boundaries = [r for r in fitted if r["kind"] in BOUNDARIES]
    score_rows = []
    for name, rows in (("All inherited fit terms", fitted), ("Phase-boundary fit terms", boundaries)):
        shared = [r for r in rows if all(r[f"scaled_{key}"] != "" for key in labels)]
        score_rows.append([name, f"{len(shared)}/{len(rows)}", *[
            f'{sum(float(r[f"scaled_{key}"])**2 for r in shared):.4f}' for key in labels
        ]])
    scores = table(["Weighted score Q", "Shared/total", *labels.values()], score_rows)

    def rmse_table(rows):
        return table(["Source", "Role", "Units", *labels.values()], [
            [r["source"], r["role"], r["units"], *[
                (f'{r[f"RMSE_{key}"]:.5g} ({r[f"coverage_{key}"]}/{r["n"]})'
                 if r[f"RMSE_{key}"] is not None else f'Unavailable (0/{r["n"]})') for key in labels
            ]] for r in rows
        ])

    # The generic inherited metrics store direct composition endpoint errors
    # as fractions. Show the endpoint-specific table in mol%-points instead.
    liquid_rows = [
        r | {"units": "mol%-points", **{
            f"residual_{key}": float(r[f"residual_{key}"]) if r[f"residual_{key}"] else None for key in labels
        }} for r in boundaries if r["kind"] == "reported composition endpoint"
    ]
    liquid_metrics = source_metrics(liquid_rows, labels, endpoints=True)
    write_csv(output / "liquid-endpoint-metrics.csv", liquid_metrics)
    comparison_metrics = metrics(activities, solvi, labels)
    write_csv(output / "source-comparison-metrics.csv", comparison_metrics)
    measured = table(["Source", "Observable", "Model", "Rows", "Bias", "RMSE"], [
        [r["source"], r["quantity"], labels[r["model"]], r["n"],
         *[f"{r[m]:.3f}" if r[m] is not None else "Unavailable" for m in ("bias", "RMSE")]]
        for r in comparison_metrics
    ])
    holdouts = table(["Whole-source solvus endpoints", "RMSE [mol%-points]", "Covered/40"], [
        [labels[key], f'{r["holdout_RMSE_mol_pct"]:.5f}', f'{r["holdout_coverage"]}/40']
        for key, r in arms.items()
    ])

    def invariant_row(label, node):
        return [label, f'{node["T"]:.3f}', *[f'{100*node["phase_x"][p]:.4f}' for p in (BCC, FCC, LIQUID)]]

    peritectic = table(["Model or evaluation", "T [K]", "δ [at.% C]", "γ [at.% C]", "Liquid [at.% C]"], [
        *[invariant_row(labels[k], r["invariants"]["peritectic"]) for k, r in arms.items()],
        *[invariant_row(r["source"], r) for r in evidence["peritectic_comparisons"]],
    ])
    buckley = evidence["peritectic_comparisons"][0]
    peritectic_errors = table(["Model − Buckley", "ΔT [K]", "Δδ [at.% C]", "Δγ [at.% C]", "Δliquid [at.% C]"], [
        [labels[key], f'{node["T"]-buckley["T"]:+.3f}', *[
            f'{100*(node["phase_x"][p]-buckley["phase_x"][p]):+.4f}' for p in (BCC, FCC, LIQUID)
        ]] for key, result in arms.items() for node in [result["invariants"]["peritectic"]]
    ])
    topology = table(["Scope", "Model", "T [K]", "Phase compositions [at.% C]"], [
        [FIGURES[f"phase-{scope}"], labels[key], f'{node["T"]:.3f}',
         ", ".join(f"{phase}: {100*x:.5f}" for phase, x in node["phase_x"].items())]
        for scope in ("graphite", "cementite", "all") for key, arm in arms.items()
        for node in arm["maps"][scope]["invariants"]
    ])
    coefficients = table(["Model", "VBBH [J/mol C]", "VBBS [J/(mol C K)]"], [
        [labels[key], r["coefficients"]["VBBH"], r["coefficients"]["VBBS"]]
        for key, r in arms.items() if key != "gustafson"
    ])

    def error(source, key, quantity):
        return next(r["RMSE"] for r in comparison_metrics
                    if (r["source"], r["model"], r["quantity"]) == (source, key, quantity))

    def figure(stem, title):
        image = b64encode((output / f"{stem}.png").read_bytes()).decode()
        return f'<h3>{escape(title)}</h3><img alt="{escape(stem)}" src="data:image/png;base64,{image}">'

    equations = (control / "report.md").read_text().split("## Equations and scope", 1)[1]
    gibbs, remainder = equations.split("```text\n", 1)[1].split("Likelihood and observations", 1)
    pressure = remainder.split("For the derivative add", 1)[1].split("## Next assessment change", 1)[0]
    selected = arms["selected"]["invariants"]["peritectic"]
    benchmark = arms["gustafson"]["invariants"]["peritectic"]
    hasebe = [error("Hasebe", key, f"{BCC} with {GRAPHITE} [% relative]") for key in labels]
    (output / "report.html").write_text(f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><title>Fe–C · Joint-013 and Gustafson</title>
<style>body{{font:16px system-ui;max-width:1450px;margin:2rem auto;padding:0 1rem}}
td,th{{padding:.28em .55em;border-bottom:1px solid #ddd;text-align:left}}
.scroll{{overflow:auto}}img{{max-width:100%}}pre{{background:#f4f5f7;padding:1rem;white-space:pre-wrap}}</style>
<h1>Fe–C · Joint-013 and Gustafson (1985)</h1>
<p>Fresh all-fixed evaluation of the full-Lobo-weight joint-013 XML, the pinned joint-011
control and the supplied Gustafson TDB. The selected peritectic is {selected["T"]:.2f} K,
versus {benchmark["T"]:.2f} K for Gustafson. Gustafson is closer to Buckley on the
temperature and all three carbon compositions. The selected model has lower RMSE
on the reported Buckley δ solidus and liquidus points than either comparison model.
Hasebe’s graphite-solvus relative
RMSE is {hasebe[1]:.2f}% for the selected model, {hasebe[0]:.2f}% for the control and
{hasebe[2]:.2f}% for Gustafson.</p>
{peritectic}{peritectic_errors}
<p>Buckley’s evaluation shares evidence with the inherited fit. The other evaluated
invariants in this table are comparisons. All models use 101325 Pa for phase maps
and endpoints. Each overview shows the Fe-rich range through the cementite
composition (x<sub>C</sub> = 0.25), and its marked regions are expanded at right.
All plotted models in a panel share the same experimental markers and phase scope.
Gustafson’s GRAPHITE and CEMENTITE are aligned with GRAPHITE_A9 and CEMENTITE_D011;
its extra diamond phase is outside the common phase set.</p>
<h2>Phase diagrams</h2>
{''.join(figure(stem, FIGURES[stem]) for stem in ("phase-graphite", "phase-cementite", "phase-all"))}
<h2>Mapped invariants by phase scope</h2>{topology}
<h2>Phase-boundary and held-out endpoint checks</h2>
<p>RMSE is shown with solved/total counts. Solidus and liquidus endpoint solves
restrict equilibrium to the reported pair, including where a third phase would
be lower. Missing measured conjugate endpoints carry no weight. The 12 extra Buckley
γ points share a source with the fit. The 40 whole-source holdouts test solid
boundaries; the archive has no verified whole-source liquid-boundary holdout.</p>
{rmse_table(liquid_metrics)}{holdouts}{rmse_table(evidence["endpoint_checks"])}
<h2>Ferrite solvi, α/γ ties and activity</h2>
<p>The table includes phase-pair composition errors relative to measured x<sub>C</sub>,
and gas-buffered checks in ppm. Smith’s three 619 °C pairs are compared as one
source; its derived graphite endpoint is a dependent comparison. Darken–Ryba’s
12 pure-Fe low-gain markers at 700 °C use the reported activity provisionally
as graphite-relative. The 600 °C LECO, precipitation branch, Chipman markers
and drawn lines are outside the comparison. Actual run pressures for Smith and
Darken–Ryba are unknown; evaluations are at nominal 101325 Pa.</p>
{measured}
{figure("new-ferrite-activities", FIGURES["new-ferrite-activities"])}
{figure("swartz-activity", FIGURES["swartz-activity"])}
<h2>Matched source residuals</h2>
<p>Historical fit rows retain their original scales. The common score uses identical
covered rows for every model and excludes 46 off-reference Scheil carbon activity
and 21 off-reference Ueda Fe activity rows. The LC models evaluate those rows at
their recorded pressure; the Gustafson TDB has no molar-volume or compression
model. The 16 missing-endpoint audit terms are excluded. Smith, Darken–Ryba and
the Swartz specimen comparisons do not enter the scores below.</p>
{scores}{rmse_table(evidence["source_scores"])}
<h2>Equations and provenance</h2>
<p>All coefficients are fixed; no optimization was performed. Only the two BCC
carbon-insertion coefficients differ between the LC models. The same insertion
law applies to α and δ. At fixed x<sub>C</sub>, ΔG = x<sub>C</sub>[ΔVBBH +
ΔVBBS(T − 1050 K)], ΔH = x<sub>C</sub>(ΔVBBH − 1050 K ΔVBBS),
ΔS = −x<sub>C</sub> ΔVBBS, and ΔCp = 0 on the mol-atoms basis. The reloaded XML
was checked against these shifts, with fixed unary references, liquid exchange,
cementite heat capacity and volume terms throughout.</p>
{coefficients}<pre>{escape(gibbs.strip())}</pre>
<p>The liquid and solid unary expressions and their piecewise temperature intervals
are given in the exact XML inputs below. R is 8.3145 J/(mol K). Solid insertion
terms are J/mol C and the solid interaction L is J/mol formula.</p>
<pre>{escape("Add " + pressure.strip().replace("`", ""))}</pre>
<p>At fixed T and P, solution chemical potentials are μ<sub>C</sub> = G +
(1−x) ∂G/∂x and μ<sub>Fe</sub> = G − x ∂G/∂x, with x = x<sub>C</sub>.
Phase diagrams trace common tangents on the lowest Gibbs-energy envelope of
the listed phases. A phase-pair endpoint has equal μ<sub>C</sub> and
μ<sub>Fe</sub> in the two phases; a line compound at x<sub>m</sub> satisfies
G<sub>m</sub> = x<sub>m</sub>μ<sub>C</sub> + (1−x<sub>m</sub>)μ<sub>Fe</sub>.
The invariant solves impose the same equality on the third phase. The diagrams
cover 630–1880 K; the endpoint and activity checks use the recorded source temperatures.</p>
<p>Activity predictions are â<sub>j</sub> = exp[(μ<sub>j</sub>−μ<sub>j</sub><sup>ref</sup>)/(RT)]
in the observed phase, with each database’s pure graphite reference for carbon
and pure liquid reference for iron. Activity residuals are
μ<sub>j</sub>−μ<sub>j</sub><sup>ref</sup>−RT ln a<sub>j</sub> in J/mol component.
For the Smith and Darken–Ryba curves, invert this equation on the dilute BCC
branch over the measured activity range (including a<sub>C</sub> &gt; 1).
Smith uses 10⁶w<sub>C</sub> and Darken–Ryba uses 10⁶w<sub>C</sub>/(1−w<sub>C</sub>),
assuming negligible initial carbon and mass gain due solely to dissolved C.
w<sub>C</sub> = x M<sub>C</sub>/[x M<sub>C</sub> + (1−x) M<sub>Fe</sub>],
with M<sub>C</sub> = 12.011 and M<sub>Fe</sub> = 55.845 g/mol.</p>
<p>For reported endpoints, r = x<sub>pred</sub>−x<sub>obs</sub>. For a known
ESPEI ZPF vertex, r = X·μ* − G<sub>phase</sub>, where μ* averages the restricted
equilibria at the known endpoints. For a stoichiometric partner,
r = x<sub>m</sub>μ<sub>C</sub>+(1−x<sub>m</sub>)μ<sub>Fe</sub>−G<sub>m</sub>
using the tangent at the observed solution-phase composition. For Browning,
r = G<sub>cem</sub> − 0.75 G<sub>α,Fe</sub> − 0.25 G<sub>graphite</sub>
− Δ<sub>f</sub>G<sub>obs</sub>; the staged observed reaction reduction uses
Δ<sub>f</sub>G<sub>obs</sub> = (Δ<sub>f</sub>G°<sub>CH₄</sub>−RT ln K°)/4.
Q = Σ(r/σ<sub>eff</sub>)² over the common reported rows. Individual
denominators in objective-terms.csv are the original source-balancing scales,
not measurement uncertainties. The original full Lobo–Geiger weight is unchanged.</p>
<p>Gustafson uses the supplied CEF solids and Redlich–Kister liquid. In each
solution solid with interstitial ratio m and carbon occupancy y, the Gibbs
energy per atom is [(1−y)G<sub>Fe:VA</sub> + yG<sub>Fe:C</sub> +
mRT(y ln y + (1−y) ln(1−y)) + y(1−y)L₀ + G<sub>mag</sub>]/(1+my).
The native magnetic term G<sub>mag</sub> on the formula-unit basis is active in
BCC only, with p = 0.4, β = 2.22 and T<sub>c</sub> = 1043 K. Write
τ = T/(T<sub>c</sub> + 10⁻⁹ K) and D = 518/1125 + (11692/15975)(1/p−1).
Then G<sub>mag</sub> = RT ln(1+β) f(T), with</p>
<pre>f(T) = 1 − [79/(140pτ) + (474/497)(1/p−1)(τ³/6 + τ⁹/135 + τ¹⁵/600)]/D,  T &lt; Tc
     = −[τ⁻⁵/10 + τ⁻¹⁵/315 + τ⁻²⁵/1500]/D,                                T &gt; Tc
     = 0,                                                                 T = Tc (native fallback).</pre>
<p>For the liquid,
G = (1−x)G<sub>Fe</sub> + xG<sub>C</sub> + RT[x ln x + (1−x) ln(1−x)] +
x(1−x)Σ<sub>k=0..2</sub>L<sub>k</sub>(2x−1)<sup>k</sup>.
Graphite uses GHSERCC; cementite is GCEM/4 per mol atoms. The exact TDB below
gives the temperature intervals, endmembers and interaction expressions.</p>
<details><summary>Run provenance</summary><pre>{escape(json.dumps(provenance, indent=2))}</pre></details>
<details><summary>Joint-011 XML</summary><pre>{escape((control / "Fe-C.xml").read_text())}</pre></details>
<details><summary>Joint-013 XML</summary><pre>{escape(selected_xml.read_text())}</pre></details>
<details><summary>{escape(reference.name)} · unmodified NIMS transcription</summary>
<pre>{escape(reference.read_text())}</pre></details>
<h2>Next assessment change</h2>
<p>Prioritize independent δ/γ or δ/liquid endpoints: the selected arm is closer to Buckley
than joint-011 but still misses the δ and liquid compositions, and Buckley is not
independent of its fit. Compare any new BCC insertion law against whole-source
high-temperature holdouts and the four peritectic coordinates, while checking
Hasebe’s graphite and cementite solvi, α/γ ties, Smith activity and the existing
liquid endpoints. Keep heat capacities frozen unless independent calorimetry
or same-phase enthalpy increments establish a curvature error.</p>
</html>""", encoding="utf-8")
