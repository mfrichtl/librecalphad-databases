"""Write the standalone report comparing ESPEI sampling and the joint-013 fit."""

from base64 import b64encode
import csv
from html import escape
import json

from fit_pressure import LIQUID, SOLIDS
from report_ferrite_sources import metrics
from report_selected_seed import FIGURES
from review_bcc_curvature import write_csv


BCC, FCC = SOLIDS


def render_report(output, control, reference, sampling, evidence, activities, solvi, labels):
    from report import table

    arms = evidence["arms"]
    with (output / "objective-terms.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    matched = [r for r in rows if r["role"] == "fit" and all(r[f"scaled_{key}"] != "" for key in labels)]
    shared_score = table(["Model", "Matched inherited rows", "Inherited Q"], [
        [labels[key], len(matched), f'{sum(float(r[f"scaled_{key}"])**2 for r in matched):.5f}']
        for key in labels
    ])
    optimizer_results = table(["Run", "VBBH [J/mol C]", "VBBS [J/(mol C K)]", "Q (590 terms)", "ΔQ vs joint-013"], [
        [label, *[f'{record["coefficients"][name]:.8f}' for name in sampling["names"]],
         f'{record["Q"]:.10f}', f'{record["Q"]-sampling["selected"]["Q"]:+.10f}']
        for label, record in [
            ("Joint-013 seed", sampling["selected"]),
            *[(f"TRF replay from {start}", fit)
              for start, fit in zip(("joint-013", "joint-011"), sampling["deterministic"], strict=True)],
            *[(f'{ensemble["id"]} best retained', ensemble["highest_retained"]) for ensemble in sampling["ensembles"]],
        ]
    ])
    topology = table(["Model", "Invariant", "T [K]", "Phase compositions [at.% C]"], [
        [labels[key], name, f'{node["T"]:.5f}' if node else "Unavailable",
         (", ".join(f"{p}: {100*x:.6f}" for p, x in node["phase_x"].items()) if node else "Unavailable")]
        for key, arm in arms.items() for name, node in arm["invariants"].items()
    ])

    def invariant_row(label, node):
        return [label, f'{node["T"]:.5f}', *[f'{100*node["phase_x"][p]:.6f}' for p in (BCC, FCC, LIQUID)]]

    peritectic = table(["Model/evaluation", "T [K]", "δ [at.% C]", "γ [at.% C]", "Liquid [at.% C]"], [
        *[invariant_row(labels[key], arm["invariants"]["peritectic"]) for key, arm in arms.items()],
        *[invariant_row(r["source"], r) for r in evidence["peritectic_comparisons"]],
    ])
    ferrite = metrics(activities, solvi, labels)
    write_csv(output / "source-comparison-metrics.csv", ferrite)
    comparisons = table(["Observable", "Model", "Units/basis", "Solved", "RMSE"], [
        *[[r["source"], labels[k], "mol%-points", f'{r[f"coverage_{k}"]}/{r["n"]}',
           f'{100*r[f"RMSE_{k}"]:.6f}' if r[f"RMSE_{k}"] is not None else "Unavailable"]
          for r in evidence["source_scores"] if r["units"] == "mole fraction" and r["role"] == "fit" for k in labels],
        *[["Whole-source solvus endpoints", labels[k], "mol%-points", f'{r["holdout_coverage"]}/40',
           f'{r["holdout_RMSE_mol_pct"]:.6f}'] for k, r in arms.items()],
        *[[r["source"], labels[r["model"]], r["quantity"], r["n"],
           f'{r["RMSE"]:.6f}' if r["RMSE"] is not None else "Unavailable"] for r in ferrite],
    ])
    diagnostics = table(["Ensemble", "Mean acceptance", "τ [steps] (VBBH / VBBS)",
                         "VBBH 5/50/95% [J/mol C]", "VBBS 5/50/95% [J/(mol C K)]"], [
        [r["ensemble"], f'{r["mean_acceptance"]:.3f}', " / ".join(f"{t:.1f}" for t in r["tau_steps"]),
         *[" / ".join(f"{q:.3f}" for q in quantiles)
           for quantiles in zip(*r["coefficient_quantiles_05_50_95"], strict=True)]]
        for r in evidence["sampling_diagnostics"]
    ])
    q = arms["mcmc"]["Q"] - arms["selected"]["Q"]
    q_trf = arms["mcmc"]["Q"] - arms["deterministic"]["Q"]
    temperatures = [arms[k]["invariants"]["peritectic"]["T"] for k in ("selected", "mcmc")]
    conclusions = (
        f"The highest retained draw changes Q by {q:+.8g} relative to the selected joint-013 XML "
        f"and by {q_trf:+.8g} relative to the better deterministic replay. "
        f"The peritectic moves from {temperatures[0]:.5f} to {temperatures[1]:.5f} K."
    )
    equations = (control / "report.md").read_text().split("## Equations and scope", 1)[1]
    equations = equations.split("## Next assessment change", 1)[0].strip()
    figures = "".join(
        f'<h3>{escape(title)}</h3><img alt="{name}" src="data:image/png;base64,'
        f'{b64encode((output / f"{name}.png").read_bytes()).decode()}">'
        for name, title in ({"walker-traces": "ESPEI walker and probability traces"} | FIGURES).items()
    )
    settings = {key: value for key, value in sampling.items() if key not in {"files", "ensembles"}}
    (output / "report.html").write_text(f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><title>Fe–C · Joint-013 ESPEI MCMC</title>
<style>body{{font:16px system-ui;max-width:1450px;margin:2rem auto;padding:0 1rem}}
td,th{{padding:.28em .55em;border-bottom:1px solid #ddd;text-align:left}}
.scroll{{overflow:auto}}img{{max-width:100%}}pre{{background:#f4f5f7;padding:1rem;white-space:pre-wrap}}</style>
<h1>Fe–C · Can ESPEI MCMC improve joint-013?</h1>
<p>{escape(conclusions)}</p>
{optimizer_results}{peritectic}
<p>Only the joint-013 full-Lobo-weight BCC insertion enthalpy and slope
were sampled. The phases, experimental selection, weights, unary references,
heat-capacity shapes, liquid exchange and pressure terms are shared across
the joint-013 seed, TRF replays and MCMC. The joint-011 control and Gustafson
are fixed evaluations. The reported draw has the highest retained likelihood
across the two ensembles; the data comparisons were not used to choose it.</p>
<h2>Sampler diagnostics</h2>{diagnostics}
<p>Each ensemble ran {sampling["walkers"]} walkers for {sampling["steps"]} steps,
discarding {sampling["warmup"]} steps per walker. The two ensembles use distinct starts
and random states, drawn around the joint-013 seed using the local residual
Jacobian with scale multipliers 0.7 and 1.6. The prior is flat on feasible
proposals; unresolved physical tangents have log probability −∞. The τ
diagnostic averages per-walker autocorrelations and sums through the initial
positive lag pairs. Compare each τ with the
{sampling["steps"]-sampling["warmup"]} retained steps per walker: a short trace or
similar ensemble quantiles alone does not establish convergence. These are
descriptive draw ranges under source-balancing weights, not experimental
confidence intervals. Full traces, RNG seeds, acceptance fractions and
both deterministic stopping messages are included in the bundle.</p>
<h2>Competing observables</h2>{comparisons}{shared_score}{topology}
<p>All diagrams and solved endpoints use 101325 Pa. Buckley’s evaluated
peritectic and extra γ endpoints share evidence with the fit. The 40 held-out
endpoints are solid boundaries. The common inherited score uses only supported
rows for all models; Gustafson has no pressure/volume model, so the 46 Scheil
and 21 Ueda off-reference activity rows are excluded from that comparison.
Smith’s 619 °C activity and the conditional Darken–Ryba 700 °C low-gain
comparison have zero weight in the fit. The latter assumes the indicated
activity is graphite-relative and all mass gain from the 12 low-gain Fe points
is dissolved C. Actual pressures are unknown; both are evaluated at 101325 Pa.
Gustafson phase names are mapped to the common five condensed phases; diamond
is outside that set.</p>
<h2>Equations, weights and input provenance</h2>
<p>I<sub>BCC</sub> = VBBH + VBBS(T−1050 K), in J/mol C with
T in K. At fixed atomic carbon fraction x the differences between LC candidates are
ΔG = x[ΔVBBH + (T−1050 K)ΔVBBS], ΔH = x[ΔVBBH − 1050 K ΔVBBS],
ΔS = −xΔVBBS, and ΔCp = 0 (mol-atoms basis). These properties were checked
after reloading the two new XML exports.</p>
<p>The matched minimized score is Q = Σ<sub>587</sub>(r/σ<sub>eff</sub>)² +
Σ<sub>treatment=24,27,34</sub>[mean(r<sub>ACR</sub>)/(500√3 J/mol C)]².
The log probability is −Q/2 − Σ ln(√(2π)σ<sub>eff</sub>) on the feasible
domain. The 587 reported rows use their archived denominators, recorded
in objective-terms.csv, with the original 1× Lobo–Geiger weight. The
16 historical missing-conjugate rows, Swartz α specimens, and all new ferrite
comparisons are outside Q. The two deterministic replays minimize Q/2 using
the original scaled TRF settings. The original model equations and physical
reference conventions follow.</p>
<pre>{escape(equations)}</pre>
<p>Carbon activity is â<sub>C</sub>=exp[(μ<sub>C</sub>−μ<sub>graphite</sub>)/(RT)]
using each model’s unary graphite. Invert this on the dilute single-phase
BCC branch for Smith and Darken–Ryba. Smith uses 10⁶w<sub>C</sub> and the
pellet mass gain uses 10⁶w<sub>C</sub>/(1−w<sub>C</sub>), where w<sub>C</sub> is
x M<sub>C</sub>/[x M<sub>C</sub>+(1−x)M<sub>Fe</sub>], with 12.011 and
55.845 g/mol, respectively.</p>
<p>Gustafson is the unmodified NIMS TDB; pycalphad evaluates its native CEF
solids (including BCC IHJ magnetism) and the Redlich–Kister liquid. The
stored endmembers and interaction functions below give the exact coefficients
and their temperature intervals. Gibbs energies are normalized to occupied
atoms and the same common-tangent and activity residual definitions are used.</p>
<details><summary>Gustafson TDB</summary><pre>{escape(reference.read_text())}</pre></details>
<details><summary>Sampling settings and input provenance</summary>
<pre>{escape(json.dumps(settings, indent=2))}</pre></details>
<h2>Diagrams and activity checks</h2>{figures}
<h2>Next assessment change</h2>
<p>Prioritize independent δ/γ or δ/liquid endpoints. Buckley shares evidence
with the fit, and the joint-013 slope acts in both α and δ. Judge any proposed
likelihood or insertion-law change first with matched deterministic runs, then
test it on a whole-source high-temperature holdout, the four peritectic
coordinates, Hasebe’s ferrite solvi and α/γ ties, Smith activity and liquid
endpoints. Preserve Cp unless independent calorimetry or enthalpy increments
show a curvature error.</p>
</html>""", encoding="utf-8")
