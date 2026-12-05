"""Standalone report for the frozen-Cp Fe Gibbs assessment."""

from base64 import b64encode
from html import escape
import json

import numpy as np

from joint_vacancy_report import (
    EQUATIONS, FERRIER_EQUATIONS, FERRIER_SOURCE, HTML_STYLE,
    MORRIS_EQUATIONS, MORRIS_SOURCE, SCHAEFERS_SOURCE, draw_desai_drops, draw_stability, rmse, table,
)


PLOT_CASES = {
    "fixed-shape-trf": ("Frozen Cp / TRF", "#16598a", "-"),
    "exact-solid-anchors": ("Exact solid anchors", "#9a5c06", ":"),
    "vacancies-trf": ("Frozen occupied Cp / vacancies", "#ae4552", "--"),
}


def write_report(output, expressions, results, cases, scores, curves, reloaded_curves, benchmarks):
    by_case = {}
    for row in scores:
        by_case.setdefault((row["fold"], row["case"]), []).append(row)

    main = results["main_fold"]
    main_key = (main, "fixed-shape-trf")
    main_rows = by_case[main_key]
    q = cases[main_key]["Q"]
    parent_q = cases[main, "desai-parent"]["Q"]
    espei_q = cases[main, "fixed-shape-espei"]["Q"]
    exact_q = cases[main, "exact-solid-anchors"]["Q"]
    vacancy_wins = sum(cases[fold, "vacancies-trf"]["Q"] < cases[fold, "fixed-shape-trf"]["Q"]
                       for fold in results["folds"])
    comparison = []
    for key, case in cases.items():
        t3, t4, melt = case["transitions"]
        a4 = next(row for row in by_case[key] if row["role"] == "evaluated transition heat")
        fusion = next(row for row in by_case[key] if row["role"] == "fusion comparison")
        comparison.append((*key, f"{case['Q']:.6f}", f"{t3['T_K']:.3f}", f"{t3['latent_H_J_mol']:.1f}",
                           f"{t4['T_K']:.3f}", f"{t4['latent_H_J_mol']:.1f}", f"{a4['prediction']:.1f}",
                           f"{melt['latent_H_J_mol']:.1f}", f"{fusion['residual']:+.1f}"))

    drops = []
    for key, observations in by_case.items():
        if key[1] not in ("fixed-shape-trf", "vacancies-trf"):
            continue
        for source, branch in ((MORRIS_SOURCE, "delta"), (FERRIER_SOURCE, "delta"),
                               (MORRIS_SOURCE, "liquid"), (FERRIER_SOURCE, "liquid"),
                               (SCHAEFERS_SOURCE, "liquid")):
            rows = drop_rows(observations, source, branch)
            status = ("independent check" if source == SCHAEFERS_SOURCE else
                      "fit" if rows[0]["training"] else "held out")
            assert all(r["training"] == rows[0]["training"] for r in rows)
            phase = "BCC_A2" if branch == "delta" else "LIQUID"
            drops.append((*key, source, branch, status, len(rows), f"{rmse(rows):.1f}",
                          f"{np.mean([r['residual'] for r in rows]):+.1f}",
                          sum(r["stable_phase_at_T"] != phase for r in rows)))

    fusion = next(row for row in main_rows if row["role"] == "fusion comparison")
    shift = -fusion["residual"]
    offset_check = []
    for source in (MORRIS_SOURCE, FERRIER_SOURCE, SCHAEFERS_SOURCE):
        residuals = np.array([r["residual"] for r in drop_rows(main_rows, source, "liquid")])
        offset_check.append((source, f"{-residuals.mean():+.1f}",
                             f"{np.sqrt(np.mean(residuals**2)):.1f}",
                             f"{np.sqrt(np.mean((residuals + shift)**2)):.1f}"))

    plots = []
    anchors = [(sorted(row["temperature_K"] for row in main_rows
                       if row["role"] in ("coexistence anchor", "imposed melt equality")), "D",
                "Benz–Elliott (legacy A4 also shown)"),
               ([next(row["temperature_K"] for row in main_rows if row["role"] == "alternative coexistence anchor")],
                "o", "Desai A4, adopted")]
    for fold in ("braun-holdout-evaluated", "cezairliyan-holdout-evaluated"):
        plots.append(draw_stability(output, fold, cases, curves, reloaded_curves,
                                    results["XML_checks"], PLOT_CASES, fixed_points=anchors))
        base = fold.removesuffix("-evaluated")
        overlays = (
            (fold, "fixed-shape-trf", "Both drops fitted", "#16598a", "-"),
            (base + "-morris-holdout-evaluated", "fixed-shape-trf", "Morris held out", "#9a5c06", ":"),
            (base + "-ferrier-holdout-evaluated", "fixed-shape-trf", "Ferrier held out", "#ae4552", "--"),
        )
        plots.append(draw_desai_drops(output, by_case, reloaded_curves, fold, overlays=overlays))
    images = "\n".join(
        f'<figure><img alt="{escape(path.stem)}" src="data:image/png;base64,{b64encode(path.read_bytes()).decode()}">'
        f"<figcaption>{escape(path.stem)}</figcaption></figure>" for path in plots
    )

    row_headers = ("Fold", "Arm", "Source", "Record", "Row", "Branch", "Property", "Role", "T [K]",
                   "Reference T [K]", "P [Pa]", "Fit?", "Observed", "Predicted", "Residual", "σ effective", "Q term")
    row_keys = ("fold", "case", "source", "file", "index", "branch", "property", "role", "temperature_K",
                "reference_temperature_K", "pressure_Pa", "training", "observed", "prediction", "residual",
                "sigma_effective", "Q_term")
    rows_table = table(row_headers, ([r[k] if r[k] is not None else "" for k in row_keys] for r in scores))
    exact_gibbs = "\n\n".join(f"{phase}: {expression}" for phase, expression in expressions.items())
    vacancy_equations = "For (Fe,Va)" + EQUATIONS.split("For (Fe,Va)", 1)[1].split("Joint objective", 1)[0]
    drop_references = (MORRIS_EQUATIONS.split("In the fixed-liquid arms", 1)[0].strip() + "\n\n"
                       + FERRIER_EQUATIONS.split("The liquid\n", 1)[0].strip())
    melt = cases[main_key]["transitions"][-1]["T_K"]
    result_table = table(("Fold", "Arm", "Q", "A3 T [K]", "A3 ΔH", "A4 T [K]", "A4 ΔH", "ΔH at Desai T",
                          "Fusion ΔH", "Residual at Vollmer T"), comparison)
    drop_table = table(("Fold", "Arm", "Source", "Branch", "Role", "n", "RMSE", "Mean residual",
                        "Drops outside assigned stable phase"), drops)
    offset_table = table(("Liquid drop series", "Shift that centers its residuals", "Current RMSE",
                          "RMSE with fusion-matching shift"), offset_check)
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<title>Unary Fe: frozen-Cp Gibbs energy</title><style>{HTML_STYLE}</style><body>
<h1>Unary Fe: frozen-Cp Gibbs energy</h1>
<p>Detached review of BCC (α and δ), FCC (γ), and liquid Fe. In the main split the
vacancy-free Desai parent replays at Q = {parent_q:.8f}; the three-coefficient TRF fit
returns Q = {q:.8f}, and the highest retained ESPEI draw gives Q = {espei_q:.8f}.
All six folds recover their own Desai objective. There is no new fit gain at fixed
shape and unchanged weights. Melting at {melt:.2f} K is imposed. Enforcing both
solid anchors exactly raises the main-fold Q to {exact_q:.5f}, with almost no
change in the solid heat balance. Reoptimizing the three terms with central
vacancies lowers Q in {vacancy_wins} of {len(results["folds"])} folds.</p>
<h2>Reference, equations and fit design</h2>
<pre>T is in K; G and H are J/mol Fe; S and Cp are J/(mol Fe K). The occupied seed G₀
functions below include the exact native Einstein, corrected Xiong and FCC two-state terms.
Freeze the two named k values from the matching vacancy-free Desai fold.
G_BCC = G₀,BCC − k_BCC (T−298.15)²/(2×1500).
G_FCC = G₀,FCC − k_FCC (T−298.15)²/(2×1500) + b_G − b_S(T−1400).
G_liq = G₀,liq + ΔH_liq − T ΔS_liq.
ΔS_liq = [G₀,liq(T_m) + ΔH_liq − G_δ,relaxed(T_m)] / T_m.
S = −∂G/∂T; H = G + TS; Cp = T∂S/∂T. ΔCp = kT/1500 for the frozen shape
relative to the seed; the three affine fit coefficients have exactly zero Cp derivative.
BCC's absolute α reference is preserved; the shift in H and S from the BCC shape is
zero at 298.15 K. H data use each acquisition's printed α reference before subtraction.
No separate δ constant, third-law entropy calibration or pressure-dependent term is introduced.
The solid coexistence anchors use differences G_final(T) − G_initial(T) = 0.
Melting satisfies the same equality by construction and contributes no residual.

Q = Σ_fit i ((prediction_i − observation_i)/σ_i)².
σ_i = base scale × √(number fitted in source/branch/property group) / JSON weight.
Base scales are 1.2 J/(mol Fe K) Cp, 80 J/mol Fe solid latent H, 3 J/mol Fe
solid G and 500 J/mol Fe drop H. These balance sources; they are not measurement errors.
Cp rows contribute a constant to Q in each vacancy-free fold; their inherited source split
still matters because each fold freezes its own slopes. Fitted coordinates (b_G/100, b_S,
ΔH_liq/1000) have bounds ±(15, 3, 5). All folds have training liquid drops and rank three.
TRF uses linear loss and ftol=xtol=gtol=1e-12. The main ESPEI run uses the same
scaled residuals, ln L = −Q/2 − n ln(2π)/2 and flat bounds. A highest retained draw
is a likelihood check, not convergence or uncertainty. The Desai parent and the
vacancy addition at fixed host coefficients are evaluated without optimization.
The exact-anchor control solves the two solid G equalities for b_G and b_S and keeps
the TRF liquid H. Its Q is evaluated with the original weights; it is not optimized.
The vacancy TRF arm optimizes the same three occupied energy coefficients with
fixed vacancy thermodynamics; ΔS_liq is rederived using relaxed δ.

{escape(vacancy_equations)}
{escape(drop_references).strip()}
Liquid near-melt observations include metastable evaluations. Absolute and XML parity
probes include all observation temperatures (including the excluded Ferrier drop),
the α reference and both sides of native branches; stability covers 300–1900 K at 1 bar.
For vacancy arms the XML represents fixed site fractions. Relaxed Cp is obtained
from the analytic relaxation derivative and checked separately by differencing the
re-minimized H; fixed-site native Cp does not include this derivative.</pre>
<details><summary>Exact effective occupied seed Gibbs expressions</summary><pre>{escape(exact_gibbs)}</pre></details>
<h2>Transition balance</h2><p>Heats and residuals are in J/mol Fe. Coexistence heats
are evaluated at their model roots; the Desai and Vollmer columns use the source
temperature. A change to the FCC affine offset moves the α→γ and γ→δ heats by
equal and opposite amounts at fixed measurement temperatures: their sum is
set by the two frozen solid shapes. The exact-anchor control tests the cost of
imposing the solid temperatures instead of balancing them against heat data.</p>{result_table}
<h2>Whole-source drop checks and the fusion offset</h2>
<p>All temperatures are phase-constrained when scoring. The drop residual is
H_phase(T) − H_BCC(T_ref) minus the observed increment. Morris and Schaefers
use 298 K; Ferrier–Olette uses 298.15 K. Both drop branches from one acquisition
are fitted or withheld together. Schaefers, including undercooled liquid, is
always withheld; Vollmer fusion, Anderson and Orr are unscored comparisons.
Ferrier and Morris each supply same-acquisition latent-heat reductions, not
independent tests. Anderson's high-T curve shares Olette–Ferrier; Orr is
related evaluated evidence. Braun's 850 ± 30 J/mol at 1664 K and the
765 ± 22 J/mol Sale–Normanton quote are comparison-only and overlap Desai's
adopted 850 ± 80 J/mol at 1667 K. Neither is an independent A4 holdout.
The pulse plateau is shared between the 1973 and 1974 publications.
The reverse split withholds both 1974 Cp specimens; archival Braun Cp is used
there while the Braun heat remains unscored. These are conditional holdouts
starting from a common seed with historical assessment ancestry.</p>
<p>At fixed Cp and T_m a hypothetical {shift:+.1f} J/mol Fe shift in liquid H
would match Vollmer at its reported temperature, shifting every liquid drop
residual by the same amount. The table is a sensitivity calculation and does
not use Vollmer as a fitting row. A constant shift does not change the
temperature dependence of the residuals.</p>{offset_table}
<p>The drop errors below use J/mol Fe. Off-phase observations retain their
source branch assignments and are evaluated phase-constrained.</p>{drop_table}
<h2>Phase stability, drop predictions and residuals</h2>
<p>Stable BCC/FCC/liquid only at 100000 Pa, with the same markers in the
overview and zooms. The α→γ and δ-region zooms are on a unary temperature axis.
Solid lines and styled curves are model calculations; the drop points are
observations. Lower panels are observation-level residuals.</p>{images}
<h2>Ranked improvements</h2>
<ol><li>Resolve the liquid enthalpy and fusion conflict with independent,
absolute-temperature drop calorimetry and a primary fusion measurement.
Recover Treverton–Margrave (1971), J. Chem. Thermodyn. 3, 473–481, for its
Fe levitation calorimetry; verify calibration, uncertainty, and any related
Margrave cuts before admitting it as independent evidence.
Use reciprocal Morris/Ferrier and Schaefers checks and compare drop residual
slopes before releasing any liquid Cp term. Recover Barth’s absolute origin
and drop membership before scoring it. Treat the 1959 Olette–Ferrier
lineage as unresolved.</li>
<li>Recover Dench–Kubaschewski, Pattison–Willows, and the original
Sale–Normanton measurement or its Normanton et al. follow-up. Verify specimen,
temperature scale, reduction, uncertainty and overlap, then test A3 and A4
heats jointly. Normanton et al. (1975) reports a 700–1500 K Fe–Co study and
cites the 1972 proceedings. Its available abstract does not establish the
provenance of the pure-Fe comparison or a new γ→δ acquisition. A single
relative affine correction cannot move both solid
heats upward. Reopen a solid Cp shape only if independent evidence locates a
consistent temperature-dependent discrepancy.</li>
<li>Keep vacancies as a sensitivity until independent phase-specific
measurements identify formation entropy or absolute occupancy. Compare the
fixed-coefficient addition with the energy-reoptimized sensitivity across
the whole-source folds.</li></ol>
<details><summary>All observed and predicted rows with residuals and weights</summary>{rows_table}</details>
<details><summary>Coefficient tables, source paths, hashes, defect and pulse evidence, XML parity</summary>
<pre>{escape(json.dumps(results, indent=2, ensure_ascii=False))}
{escape(json.dumps(benchmarks, indent=2, ensure_ascii=False))}</pre></details>
<h2>Replay</h2><pre>PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 PYTHONPATH=. python "$bundle/inputs/FE-fit-fixed-energy.py" \\
  --parent "$bundle/inputs/desai-parent" --output /path/to/fresh-run</pre>
<p>Run from the database checkout with the versions listed above. The
parent manifest and every referenced file are verified before reuse. The new
manifest covers the detached XMLs, residuals, traces, standalone HTML and
embedded plot files. This assessment does not authorize installation.</p></body></html>"""
    (output / "report.html").write_text(html)


def drop_rows(rows, source, branch):
    return [r for r in rows if r["source"] == source and r["branch"] == branch and r["initial"] is None
            and r["role"] != "author-excluded liquid drop"]
