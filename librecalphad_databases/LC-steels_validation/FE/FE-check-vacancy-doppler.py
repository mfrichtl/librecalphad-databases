"""Check fixed unary Fe vacancy trials against separate positron wing scans."""

import argparse
import base64
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
import json
from pathlib import Path
import runpy
from shutil import copyfile

from espei.datasets import check_dataset, load_datasets
import numpy as np
from pycalphad import Database, variables as v
from scipy.optimize import minimize_scalar
from scipy.special import expit
from symengine import Lambdify


CONTROL = "FE-review-vacancies.py"
EV_TO_J_MOL = 96485.33212331002
PIVOT = 1400.0  # Numerical reference for log odds, never evaluated as BCC data.
SOURCES = {
    "Maier": ("Maier1978BccPositron", "Maier1978",
              ("fig-3-2-alpha", "fig-3-3-alpha"), "fig-3-5-delta", "text-bcc"),
    "Schaefer": ("Schaefer1977IronVacancies", "Schaefer1977",
                 ("fig-1-alpha-furnace",), "fig-1-delta", "table-1-pm-bcc"),
}
CONTROL_CASES = {f"CEF s={s}": f"fe-vacancies-s{s}.xml" for s in ("0", "1.5", "3")}
DOMAINS = {"alpha": (1043, 1183), "delta": (1665, 1750)}

EQUATIONS = """The saved vacancy CEF has G per mole occupied Fe:
G(T,x) = G₀(T) + Ax/(1−x) + xL(T) + RT[(1−x)ln(1−x)+x ln(x)]/(1−x).
The equilibrium Fe-site vacancy fraction x solves A + (1−x)² L(T) + RT ln(x) = 0.
Here A = 250000 J/mol sites; L = H_PM − A − sRT in the scored PM ranges.
H_PM = 1.79 eV/vacancy, s = S_PM/R = 0, 1.5 or 3, fixed in the saved XMLs.
G₀ is the fixed, fully occupied Fe BCC model and cancels in the stationarity equation.
R is pycalphad's gas constant, T is kelvin, and x is a dimensionless site fraction.
The separate literature-shape comparisons use x = exp[−H/(RT)] with H fixed from
the respective paper's joint BCC reduction and zero entropy as a scale convention only.
1 eV/event = 96485.33212331002 J/mol events. Neither literature curve is a new CEF.

Detector response (no detrapping, constant non-vacancy and trapped endpoints):
W(T) = (1−f) W_nt + f W_t, f = a/(1+a), a = K x(T).
Equivalently f = logistic[b + ln(x(T)) − ln(x(1400 K))],
where K = σ τ_nt is a nonnegative detector capture factor and b = ln[K x(1400 K)].
1400 K is a numerical pivot for the BCC expression, not a measurement or a stable BCC state.
W, W_nt, W_t and f are dimensionless; σ is per unit vacancy site fraction (s⁻¹),
and τ_nt is in seconds. Fit W_nt, W_t and b separately for each instrument and case.
For each b in [−20,20], solve linear least squares for W_nt and W_t; refine minima
on a grid of 161 b values with bounded scalar optimization (xatol=10⁻⁹), compare
with the endpoints, then require 0 ≤ W_t ≤ W_nt ≤ 1 at the selected solution.
Objective is the unweighted sum of (predicted W − measured W)² over the selected rows,
with equal weight per marker, no uncertainties inferred, no source weighting and
no pooled detector parameters. Fit on (i) α+δ or (ii) α only, then predict withheld δ.
For the vacancy-free control x = 0, W is the α+δ or α-only training mean.
W residuals are prediction minus observation. No thermodynamic parameter was optimized.
"""


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read_record(path, bibtex, output):
    data = json.loads(path.read_text())
    check_dataset(data)
    if (data["bibtex"], data["output"], data["components"], data["phases"], data["disabled"]) != (
        bibtex, output, ["FE", "VA"], ["BCC_A2"], True
    ):
        raise ValueError(f"Unexpected source record: {path}")
    return data


def observations(directory, name):
    bibtex, stem, alpha, delta, reduction = SOURCES[name]
    paths = []
    rows = []
    for branch, names in (("alpha", alpha), ("delta", (delta,))):
        lower, upper = DOMAINS[branch]
        for suffix in names:
            path = directory / f"FE-POSITRON_DOPPLER_W-BCC_A2-{stem}-{suffix}.json"
            paths.append(path)
            record = read_record(path, bibtex, "POSITRON_DOPPLER_W")
            for index, (t, (w,)) in enumerate(zip(record["conditions"]["T"], record["values"][0], strict=True), 1):
                if lower <= t < upper:
                    rows.append((branch, t, w, path.name, index))
    path = directory / f"FE-VACANCY_FORMATION_E-BCC_A2-{stem}-{reduction}.json"
    paths.append(path)
    enthalpy = read_record(path, bibtex, "VACANCY_FORMATION_E")["values"][0][0][0]
    if load_datasets(paths) or len(load_datasets(paths, include_disabled=True)) != len(paths):
        raise ValueError(f"Unexpected ESPEI dataset selection for {name}")
    if sum(row[0] == "alpha" for row in rows) < 4 or sum(row[0] == "delta" for row in rows) < 2:
        raise ValueError(f"Insufficient phase-resolved BCC evidence for {name}")
    return sorted(rows), enthalpy, paths


def fit_response(log_relative_x, observed, training):
    """Profile the three-parameter detector fit; never optimize vacancy chemistry."""
    if log_relative_x is None:
        wing = float(np.mean(observed[training]))
        return np.full_like(observed, wing), {"W_nt": wing}, False

    def evaluate(log_odds):
        fraction = expit(log_odds + log_relative_x)
        design = np.column_stack((1 - fraction, fraction))
        coefficients = np.linalg.lstsq(design[training], observed[training], rcond=None)[0]
        predicted = design @ coefficients
        residuals = predicted[training] - observed[training]
        return float(residuals @ residuals), coefficients, predicted

    grid = np.linspace(-20, 20, 161)
    objective = [evaluate(b)[0] for b in grid]
    candidates = [grid[0], grid[-1]]
    for i in range(1, len(grid) - 1):
        if objective[i] <= min(objective[i - 1], objective[i + 1]):
            fit = minimize_scalar(lambda b: evaluate(b)[0], bounds=(grid[i - 1], grid[i + 1]),
                                  method="bounded", options={"xatol": 1e-9})
            if not fit.success:
                raise ValueError(f"Detector fit failed: {fit.message}")
            candidates.append(fit.x)
    log_odds = min(candidates, key=lambda b: evaluate(b)[0])
    _, (untrapped, trapped), predicted = evaluate(log_odds)
    if not 0 <= trapped <= untrapped <= 1:
        raise ValueError("Profile optimum has nonphysical detector endpoints")
    return predicted, {"W_nt": float(untrapped), "W_t": float(trapped),
                       "log_odds_at_pivot": float(log_odds)}, bool(abs(log_odds) == 20)


def evaluate_source(name, rows, cases):
    t = np.array([row[1] for row in rows])
    observed = np.array([row[2] for row in rows])
    alpha = np.array([row[0] == "alpha" for row in rows])
    delta = ~alpha
    metrics, evidence, curves = [], [], {}
    for case, occupancy in cases.items():
        fractions = np.zeros_like(t, dtype=float) if occupancy is None else np.array([occupancy(ti) for ti in t])
        pivot = None if occupancy is None else occupancy(PIVOT)
        relative = None if pivot is None else np.log(fractions / pivot)
        for selection, training in (("alpha+delta", np.ones_like(alpha)), ("alpha-only", alpha)):
            prediction, parameters, at_bound = fit_response(relative, observed, training)
            if pivot is not None:
                parameters["K"] = float(np.exp(parameters["log_odds_at_pivot"]) / pivot)
            residuals = prediction - observed
            metrics.append({
                "source": name, "model": case, "training": selection, "parameters": parameters,
                "log_odds_bound_hit": at_bound,
                "SSE_training": float(residuals[training] @ residuals[training]),
                "RMSE_W_alpha": float(np.sqrt(np.mean(residuals[alpha] ** 2))),
                "RMSE_W_delta": float(np.sqrt(np.mean(residuals[delta] ** 2))),
                "x_at_1750_K": (None if case == "literature shape" else
                                 0.0 if occupancy is None else occupancy(1750)),
            })
            for row, pred, error, fraction, used in zip(rows, prediction, residuals, fractions, training, strict=True):
                x_or_proxy = float(fraction)
                evidence.append((name, case, selection, *row, float(pred), float(error), x_or_proxy, bool(used)))
            for branch in DOMAINS:
                temps = t[alpha if branch == "alpha" else delta]
                grid = np.linspace(temps.min(), temps.max(), 80)
                if occupancy is None:
                    wing = np.full_like(grid, parameters["W_nt"])
                else:
                    x = np.array([occupancy(ti) for ti in grid])
                    trapped = expit(parameters["log_odds_at_pivot"] + np.log(x / pivot))
                    wing = parameters["W_nt"] * (1 - trapped) + parameters["W_t"] * trapped
                curves[case, selection, branch] = grid, wing
    return metrics, evidence, curves


def plot_review(output, scans, curves, evidence):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    for column, (name, rows) in enumerate(scans.items()):
        signal, residual = axes[:, column]
        for branch in DOMAINS:
            points = [(t, w) for p, t, w, *_ in rows if p == branch]
            signal.scatter(*zip(*points), color="black", s=16, label="measured" if branch == "alpha" else None)
        for case, color in zip(("vacancy-free", "CEF s=1.5", "literature shape"), ("#777777", "#165a95", "#b14b32")):
            for branch in DOMAINS:
                grid, wing = curves[name][case, "alpha+delta", branch]
                signal.plot(grid, wing, color=color, label=case if branch == "alpha" else None)
            grid, wing = curves[name][case, "alpha-only", "delta"]
            signal.plot(grid, wing, color=color, linestyle=":", label=None)
            points = [(row[4], 1e4 * row[9]) for row in evidence
                      if row[0] == name and row[1] == case and row[2] == "alpha+delta"]
            residual.scatter(*zip(*points), s=16, color=color, alpha=0.75)
        signal.set(title=f"{name} · dotted: α-only prediction in δ", ylabel="Wing fraction W")
        signal.legend(fontsize=8)
        residual.axhline(0, color="black", linewidth=0.6)
        residual.set(xlabel="Temperature (K)", ylabel="α+δ fit residual (×10⁻⁴ W)")
    fig.savefig(output / "doppler.png", dpi=150)
    plt.close(fig)


def report(output, metrics, provenance, experimental_rows):
    embedded = base64.b64encode((output / "doppler.png").read_bytes()).decode("ascii")
    body = []
    for row in metrics:
        occupancy = row["x_at_1750_K"]
        fields = [row["source"], row["model"], row["training"],
                  f'{1e4 * row["RMSE_W_alpha"]:.3f}', f'{1e4 * row["RMSE_W_delta"]:.3f}',
                  "—" if occupancy is None else f"{1e6 * occupancy:.3f}",
                  json.dumps(row["parameters"], sort_keys=True)]
        body.append("<tr>" + "".join(f"<td>{escape(field)}</td>" for field in fields) + "</tr>")
    observations = []
    for row in experimental_rows:
        name, case, training, branch, t, observed, file, marker, prediction, residual, x, used = row
        fields = [name, case, training, branch, t, f"{observed:.4f}", file, marker,
                  f"{prediction:.7f}", f"{residual:+.7f}", f"{x:.8g}", used]
        observations.append("<tr>" + "".join(f"<td>{escape(str(field))}</td>" for field in fields) + "</tr>")
    (output / "report.html").write_text(f"""<!doctype html><html lang="en"><meta charset="utf-8">
<title>Unary Fe vacancy Doppler check</title>
<style>body{{max-width:1200px;margin:2rem auto;padding:0 1rem;font:16px system-ui}}
table{{border-collapse:collapse}}td,th{{padding:.4rem;border:1px solid #bbb;text-align:left}}
img{{width:100%}}pre{{white-space:pre-wrap}}details{{margin:1rem 0}}</style>
<h1>Detached Fe vacancy model: Doppler validation</h1>
<p>Two separate Fe acquisitions, analyzed in the measured observable. The fixed vacancy CEF
and the literature activation shapes can describe the joint α/δ signal after fitting their detector response.
These are conditional signal checks. The δ-only holdout tests extrapolation from α without the trapped endpoint;
all points in a fitted α+δ scan are in sample. α-only fits have substantially larger δ residuals.
The entropy cases produce nearly coincident W curves because the fitted capture factor compensates
for the occupancy scale. The literature-shape curve energies come from the papers' own α+δ reductions
(1.50 eV Maier, 1.53 eV Schaefer); their α-only response fits therefore retain prior information from δ.
Only the De Schepper-based CEF and the vacancy-free detector floor provide δ holdouts without that reuse.</p>
<p>Only observed paramagnetic BCC phases are scored: α from 1043 K to below 1183 K, and δ from
1665 K to below 1750 K. Cooler α can include a temperature-dependent baseline, and FCC has no explicit vacancy
model in the control. Ta, Nb and W do not constrain unary Fe. The phase-constrained CEF at 1 bar is used for the
vacancy fraction (it contains no formation-volume term); detector vacuum is retained in the source snapshots.
The stage uses separately fitted detector coefficients and shared simplified trapping assumptions.
There is no calibrated capture rate, independent entropy, statistical weighting or acceptance threshold.</p>
<h2>Equations and objective</h2><pre>{escape(EQUATIONS)}</pre>
<h2>Signal and residuals</h2><img alt="Wing observations, predictions and residuals" src="data:image/png;base64,{embedded}">
<p>The literature activation curves are shape comparators, so their arbitrary occupancy
normalization is omitted from the ppm column. The constant vacancy-free response is a detector-model
floor; it does not cover non-vacancy mechanisms that could give temperature-dependent W.</p>
<table><thead><tr><th>Source</th><th>Case</th><th>Fit rows</th><th>α RMSE (×10⁻⁴ W)</th>
<th>δ RMSE (×10⁻⁴ W)</th><th>x(1750 K), ppm</th><th>Detector coefficients</th></tr></thead>
<tbody>{''.join(body)}</tbody></table>
<details><summary>Observed rows, predictions and signed residuals</summary>
<table><thead><tr><th>Source</th><th>Case</th><th>Fit rows</th><th>Phase</th><th>T (K)</th><th>Observed W</th><th>Archive JSON</th>
<th>Marker row</th><th>W predicted</th><th>Residual</th><th>x or literature shape proxy</th><th>In fit</th></tr></thead>
<tbody>{''.join(observations)}</tbody></table></details>
<h2>Next checks, in order</h2><ol>
<li>Constrain the trapped endpoint and detector capture factor independently; until then retain the separate
scans and do not infer S<sub>f</sub> from fitted K or the plateau.</li>
<li>Audit phase-resolved high-temperature calorimetry before separating vacancy-free and relaxed Fe
thermochemistry; the Doppler comparison does not test heat capacity.</li></ol>
<h2>Provenance and replay</h2><p>Use the exact parent control and archive JSON snapshots listed below.
Only the explicitly selected validated BCC records were read; stock ESPEI supplies dataset validation, not a likelihood
for this detector observable. Run to a fresh destination.</p>
<pre>python FE-check-vacancy-doppler.py --parent vacancies-001 --datasets source-json --output replay-doppler</pre>
<pre>{escape(json.dumps(provenance, indent=2))}</pre></html>""")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent", type=Path, required=True, help="Trusted vacancies-001 bundle; runs its saved helper")
    parser.add_argument("--datasets", type=Path, required=True, help="Exact Fe evaluated JSON directory")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    parent_manifest = args.parent / "manifest.json"
    parent = json.loads(parent_manifest.read_text())
    if parent["status"] != "not_optimized" or (args.parent / ".incomplete").exists():
        raise ValueError("Expected a completed, fixed unary vacancy control")
    members = (CONTROL, "vacancy-enthalpies.json", *CONTROL_CASES.values())
    for name in members:
        if digest(args.parent / name) != parent["sha256"][name]:
            raise ValueError(f"Parent control hash mismatch: {name}")
    helper = runpy.run_path(str(args.parent / CONTROL))
    r = float(v.R)
    cases = {"vacancy-free": None}
    for case, filename in CONTROL_CASES.items():
        db = Database(str(args.parent / filename))
        interaction = db.symbols["FEVINT"]
        compiled = Lambdify([v.T], [interaction, interaction.diff(v.T), interaction.diff(v.T, 2)], backend="llvm")
        cases[case] = lambda t, compiled=compiled: helper["correction"](float(t), compiled)[0]

    scans, curves, metrics, evidence, sources = {}, {}, [], [], {}
    for name in SOURCES:
        rows, energy, paths = observations(args.datasets, name)
        scans[name] = rows
        source_cases = {**cases, "literature shape": lambda t: float(np.exp(-energy / (r * t)))}
        source_metrics, source_evidence, curves[name] = evaluate_source(name, rows, source_cases)
        metrics.extend(source_metrics)
        evidence.extend(source_evidence)
        sources.update({path.name: digest(path) for path in paths})

    output = args.output
    output.mkdir()
    incomplete = output / ".incomplete"
    incomplete.touch()
    snapshots = output / "source-json"
    snapshots.mkdir()
    for name, expected in sources.items():
        snapshot = snapshots / name
        copyfile(args.datasets / name, snapshot)
        if digest(snapshot) != expected:
            raise ValueError(f"Dataset changed during review: {name}")
    copied_script = output / Path(__file__).name
    copyfile(__file__, copied_script)
    provenance = {
        "data_archive_path": "ESPEI-datasets/datasets/1-unary/Fe/evaluated", "dataset_sha256": sources,
        "parent_manifest_sha256": digest(parent_manifest), "parent_members_sha256": {n: parent["sha256"][n] for n in members},
        "script_sha256": digest(copied_script),
        "software": {package: version(package) for package in ("espei", "pycalphad", "pycalphad-xml",
                                                              "numpy", "scipy", "symengine", "matplotlib")},
    }
    with (output / "rows.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("source", "case", "training", "branch", "T_K", "observed_W", "dataset_file", "marker_row",
                         "predicted_W", "residual_W", "vacancy_site_fraction_or_literature_shape", "used_for_fit"))
        writer.writerows(evidence)
    plot_review(output, scans, curves, evidence)
    report(output, metrics, provenance, evidence)
    manifest = {"status": "detector_response_fit_only", "provenance": provenance, "metrics": metrics,
                "sha256": {str(p.relative_to(output)): digest(p) for p in sorted(output.rglob("*"))
                           if p.is_file() and p != incomplete}}
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    incomplete.unlink()


if __name__ == "__main__":
    main()
