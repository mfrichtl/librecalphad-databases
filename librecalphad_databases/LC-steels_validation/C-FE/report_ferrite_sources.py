"""Assemble the standalone report for the new Fe–C ferrite sources."""

from base64 import b64encode
import csv
from html import escape

import numpy as np

from fit_pressure import GRAPHITE, LIQUID, SOLIDS
from review_bcc_curvature import write_csv


BCC, FCC = SOLIDS


def metrics(activities, solvi, labels):
    rows = []
    for source in dict.fromkeys(r["source"] for r in activities):
        for key in labels:
            data = [r["residual_ppm"] for r in activities if r["source"] == source and r["model"] == key]
            rows.append({"source": source, "quantity": "ppm", "model": key, "n": len(data),
                         "bias": float(np.mean(data)), "RMSE": float(np.sqrt(np.mean(np.square(data))))})
    for source, partner, phase in dict.fromkeys((r["source"], r["partner"], r["phase"]) for r in solvi):
        other_phase = BCC if phase == partner else partner
        for key in labels:
            data = [100*r["relative_error"] for r in solvi
                    if (r["source"], r["partner"], r["phase"], r["model"]) == (source, partner, phase, key)
                    and r["relative_error"] is not None]
            rows.append({"source": source, "quantity": f"{phase} with {other_phase} [% relative]", "model": key,
                         "n": len(data), "bias": float(np.mean(data)) if data else None,
                         "RMSE": float(np.sqrt(np.mean(np.square(data)))) if data else None})
    return rows


def render_report(output, saved, reference, evidence, activities, solvi, labels):
    from report import table

    arms = evidence["arms"]
    measured = metrics(activities, solvi, labels)
    write_csv(output / "source-comparison-metrics.csv", measured)

    def metric(source, key, quantity="ppm"):
        return next(r["RMSE"] for r in measured if (r["source"], r["model"], r["quantity"]) == (source, key, quantity))

    def display_source(rows):
        return table(["Source", "Role", "Units", "Rows", *labels.values()], [
            [r["source"], r["role"], r["units"], r["n"], *[
                (f'{r[f"RMSE_{key}"]:.5g} ({r[f"coverage_{key}"]}/{r["n"]})'
                 if r[f"RMSE_{key}"] is not None else "Unavailable") for key in labels]] for r in rows
        ])

    def matched_q(rows):
        shared = [r for r in rows if r["role"] == "fit" and all(r[f"scaled_{key}"] for key in labels)]
        return [len(shared), *[sum(float(r[f"scaled_{key}"])**2 for r in shared) for key in labels]]

    with (output / "objective-terms.csv").open() as stream:
        count, *scores = matched_q(list(csv.DictReader(stream)))
    scores = table(["Common inherited terms", *labels.values()], [[count, *[f"{q:.4f}" for q in scores]]])
    optimized = table(["Arm", "VBBH [J/mol C]", "Inherited Q", "Swartz δ Q", "Smith Q", "Matched total Q"], [
        [labels[k], f'{r["coefficients"]["VBBH"]:.3f}', *[
            f'{r[q]:.4f}' for q in ("Q_inherited", "Q_swartz_delta", "Q_smith", "Q_matched")
        ]] for k, r in arms.items() if k != "gustafson"
    ])

    def invariant_row(label, node):
        return [label, f'{node["T"]:.3f}', *[f'{100*node["phase_x"][p]:.4f}' for p in (BCC, FCC, LIQUID)]]

    invariant = table(["Model or evaluation", "T [K]", "δ [at.% C]", "γ [at.% C]", "Liquid [at.% C]"], [
        *[invariant_row(labels[k], r["invariants"]["peritectic"]) for k, r in arms.items()],
        *[invariant_row(r["source"], r) for r in evidence["peritectic_comparisons"]],
    ])
    topology = table(["Model", "Invariant", "T [K]", "Phase compositions [at.% C]"], [
        [labels[key], name, f'{node["T"]:.3f}' if node else "Unavailable",
         ", ".join(f"{phase}: {100*x:.5f}" for phase, x in node["phase_x"].items()) if node else "Unavailable"]
        for key, arm in arms.items() for name, node in arm["invariants"].items()
    ])
    new_comparison = table(["Source", "Observable", "Model", "Rows", "Bias", "RMSE"], [
        [r["source"], r["quantity"], labels[r["model"]], r["n"],
         f'{r["bias"]:.3f}' if r["bias"] is not None else "Unavailable",
         f'{r["RMSE"]:.3f}' if r["RMSE"] is not None else "Unavailable"] for r in measured
    ])
    smith = [metric("Smith (1962)", key) for key in labels]
    darken = [metric("Darken–Ryba (1979)", key) for key in labels]
    hasebe = [metric("Hasebe", key, f"{BCC} with {GRAPHITE} [% relative]") for key in labels]
    recommendation = (
        f"The Smith-fitted offset makes both new series worse: Smith {smith[0]:.2f} → {smith[2]:.2f} wt ppm RMSE, "
        f"Darken–Ryba {darken[0]:.2f} → {darken[2]:.2f} ppm RMSE. "
        f"Hasebe's graphite solvus changes from {hasebe[0]:.2f}% to {hasebe[2]:.2f}% relative RMSE. "
        "Keep the pinned coefficients and the existing heat capacities. The constant fit trades ferrite "
        "agreement for a better Swartz δ term. The prior matched offset/slope release moved the peritectic "
        "and worsened ferrite solvi and α/γ ties. A second slope fit is not warranted by this result. "
        "Prioritize an independent ferrite series near 682–702 °C and an independent δ tie series. "
        "Test a revised insertion law only if the independent ferrite holdout improves alongside the direct "
        "Hasebe graphite solvus, without degrading the peritectic's four coordinates, α/γ or liquid boundaries."
    )
    equations = (saved / "report.md").read_text().split("## Equations and scope", 1)[1]
    equations = equations.split("## Next assessment change", 1)[0].strip()
    figures = "".join(f'<h3>{escape(p.stem)}</h3><img alt="{escape(p.stem)}" src="data:image/png;base64,'
                      f'{b64encode(p.read_bytes()).decode()}">' for p in sorted(output.glob("*.png")))
    text = f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><title>Fe–C · New ferrite evidence</title>
<style>body{{font:16px system-ui;max-width:1500px;margin:2rem auto;padding:0 1rem}}
td,th{{padding:.25em .45em;border-bottom:1px solid #ddd;text-align:left}}
img{{max-width:100%}}pre{{background:#f4f5f7;padding:1rem;white-space:pre-wrap}}</style>
<h1>Fe–C · New ferrite evidence and constant insertion shift</h1>
<p>{escape(recommendation)}</p>
<h2>New ferrite comparisons and matched objective</h2>
<p>Smith (619 °C) is one gas–assay source. Its derived saturation estimate is a dependent
comparison with zero weight and its cementite estimate is not used. Darken–Ryba (700 °C)
is a zero-weight, conditional gas-buffered check of 12 low-gain Fe markers, with its
activity used as plotted and provisionally graphite-relative. The 600 °C LECO assays,
Chipman markers, drawn curves and precipitation points are excluded. Actual run
pressures are unknown for both series; their model evaluations use 101325 Pa.</p>
{new_comparison}{optimized}
<p>The common inherited score below uses only reported rows with predictions from all models.
It excludes 67 off-reference pressure activity rows that Gustafson cannot benchmark as
pressure-dependent, and any unsupported endpoints. It uses the same weights throughout.
The full inherited scores above retain all original conditions and weights.</p>
{scores}
<h2>Competing boundaries and invariants</h2>
<p>All endpoints and phase diagrams use 101325 Pa. Buckley’s evaluated peritectic shares
evidence with fitted endpoints; the additional 12 γ endpoint checks share that source.
The 40 whole-source endpoints and 89 Swartz α specimens remain comparisons. Model
phase names are aligned for display; the supplied Gustafson TDB was used unchanged.
Pressure/volume comparisons are unavailable for Gustafson.</p>
{invariant}{topology}{display_source(evidence["endpoint_checks"])}
<h2>Matched measurements by source</h2>{display_source(evidence["source_scores"])}
<h2>Diagrams and ferrite comparisons</h2>{figures}
<h2>Equations, weights, and provenance</h2>
<p>All LC arms use the following pinned Gibbs laws. The sole fitted value is VBBH in
I<sub>BCC</sub> = VBBH + VBBS(T−1050 K). At fixed atomic carbon fraction x, ΔG = ΔH =
x ΔVBBH (J/mol atoms), ΔS = ΔCp = 0. VBBS, other coefficients, unary references,
liquid exchange, and volume terms stay fixed. The same law applies to α and δ.
The stored coefficient and fixed-composition G/H/S/Cp differences were checked
after reloading each XML.</p>
<pre>{escape(equations)}</pre>
<p>The minimized cost is Q/2, with
Q = Σ<sub>587</sub>(r/σ)² +
Σ<sub>treatment=24,27,34</sub>[mean(r<sub>ACR</sub>)/(500√3 J/mol C)]² +
w<sub>Smith</sub>[mean(r<sub>ACR</sub>)/(500 J/mol C)]².
w<sub>Smith</sub> is 0 or 1, grouping the three Smith pairs as one term.
The σ scales are balancing constants, not estimated uncertainties.
The reported matched total uses w = 1 for every LC arm. The 16 unreported-conjugate
terms are audit only. TRF uses the recorded physical scale, unbounded coordinates,
central differences and linear loss. Pinned and Gustafson are all-fixed evaluations.</p>
<p>For both ferrite comparisons solve μ<sub>C,BCC</sub>−μ<sub>C,graphite</sub>=RT ln a<sub>C</sub>
on the dilute single-phase BCC branch. Smith’s plotted total-carbon measurements
are compared with 10⁶w<sub>C</sub> (wt ppm). Darken–Ryba is compared with
q=10⁶w<sub>C</sub>/(1−w<sub>C</sub>) (ppm of initial pellet mass), assuming negligible
initial carbon and only dissolved C contributes to the gain.
w<sub>C</sub>=xM<sub>C</sub>/[xM<sub>C</sub>+(1−x)M<sub>Fe</sub>], with M<sub>C</sub>=12.011
and M<sub>Fe</sub>=55.845 g/mol. Activity-reference gas calculations are documented
in the staged source JSONs. Both model curves are drawn over the observation range.</p>
<p>Gustafson uses the TDB's CEF solids and Redlich–Kister liquid with pycalphad’s native ideal and
magnetic terms. CEF uses sublattice products for endmembers, sublattice fractions
for ideal mixing, and the TDB’s Redlich–Kister interaction terms; formula-unit
energies are divided by the occupied atom count. No volume/compression terms enter.
The exact parameter and function expressions, model definitions and T intervals
of the NIMS transcription are included below. The manifest hashes the original
TDB bytes, input data, code and outputs; engine versions are in optimization.json.</p>
<details><summary>Gustafson TDB input</summary><pre>{escape(reference.read_text())}</pre></details>
</html>"""
    (output / "report.html").write_text(text)
