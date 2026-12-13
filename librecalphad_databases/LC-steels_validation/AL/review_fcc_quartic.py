"""Fit a single solid-side Al excess Cp coefficient with the FCC baseline frozen."""

import argparse
from base64 import b64encode
from collections import Counter
from functools import partial
from html import escape
from importlib.metadata import version
from io import BytesIO
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from fcc_dilation import HIGH, INPUTS, LOW, DilationInputs
from fit_fcc_dilation import (
    BIGDELI, CP, DH, R, benchmark_details, bigdeli_curves, candidate_rows, cp_review,
    digest, enthalpy_review, metrics, ordinates, verify_manifest, write_csv, write_json,
)
from fit_joint_energy import (
    BASIS, FCC, FREEZING, FUSION, PUBLISHED, T_REF, data, fcc_cp, fcc_properties,
    liquid_shape, shifted,
)


BASE, FIT, ENDPOINT = "Frozen dilation", "Quartic fit", "Endpoint-matched quartic"
STYLES = dict(zip((BASE, FIT, ENDPOINT, *BIGDELI),
                  ("C1-", "C0-", "C4-.", "C2--", "C3-."), strict=True))
HOLDOUTS = {
    "Kramer–Nölting": (101325, (("KramerNoelting1972-fig-7", 91),)),
    "Pochapsky": (0, (("Pochapsky1953-fig-2-cross", 6), ("Pochapsky1953-fig-2-open-circle", 11))),
}
HOLDOUT_PATHS = {
    name: FCC / f"CPM/AL-CPM-FCC_A1-{name}.json"
    for _, sources in HOLDOUTS.values() for name, _ in sources
}
PARENT_CANDIDATE = Path("parents/fcc/fcc-dilation/candidate.json")


def copy_inputs(out, parent, datasets):
    raw_manifest, hashes = verify_manifest(parent)
    paths = (*CP, *(entry[0] for entry in DH.values()), *INPUTS, *BIGDELI.values(),
             FREEZING, FUSION, *HOLDOUT_PATHS.values())
    files = {Path("parent-manifest.json"): (parent / "manifest.json", raw_manifest)}
    for path in paths:
        name = Path("inputs") / path
        source = datasets / path
        raw = source.read_bytes()
        if path not in HOLDOUT_PATHS.values() and digest(raw) != hashes[name.as_posix()]:
            raise ValueError(f"Dataset does not match the verified parent: {path}")
        files[name] = (source, raw)
    for name in (Path("summary.json"), PARENT_CANDIDATE):
        source = parent / name
        raw = source.read_bytes()
        if digest(raw) != hashes[name.as_posix()]:
            raise ValueError(f"Parent evidence changed: {name}")
        files[Path("parent") / name] = (source, raw)
    here = Path(__file__).resolve().parent
    for name in ("fcc_dilation.py", "fit_fcc_dilation.py", "fit_joint_energy.py",
                 "bigdeli_baseline.py", "fcc_volume.py", "fcc-model-selection.md", Path(__file__).name):
        source = here / name
        raw = source.read_bytes()
        if name in hashes and name != "fcc-model-selection.md" and digest(raw) != hashes[name]:
            raise ValueError(f"Evaluator changed since the joint-energy parent: {name}")
        files[Path(name)] = (source, raw)
    for path, (_, raw) in files.items():
        destination = out / path
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(raw)
    records = {path.relative_to("inputs"): json.loads(raw)
               for path, (_, raw) in files.items() if path.parts[0] == "inputs"}
    return files, records


def correction(t, amplitude):
    """G, H, S and Cp of the additive quartic, including the held-constant tail."""
    t = np.asarray(t, dtype=float)
    u = np.minimum(t, HIGH)
    dh = amplitude * ((u**5 - T_REF**5) / (5 * HIGH**4) + (t - u))
    ds = amplitude * ((u**4 - T_REF**4) / (4 * HIGH**4) + np.log(t / u))
    return dh - t * ds, dh, ds, amplitude * (u / HIGH)**4


def fit_amplitude(out, records, rows, snapshot, baseline, files):
    from libreCalphad.fitting import fit_heat_capacity_candidate, save_candidate

    configuration = snapshot["provenance"]["model_configuration"]["symbolic"]
    terms = snapshot["coefficients"]["symbolic"]
    model = {
        "symbolic": {
            "expression": configuration["expression"],
            "temp_bounds": configuration["temp_bounds"],
            **{name: [value, "fix"] for name, value in terms.items()},
        },
        "symbolic_quartic": {
            "expression": "q*(T/Tstar)**4", "temp_bounds": configuration["temp_bounds"],
            "Tstar": [HIGH, "fix"], "q": [0.5, [0., np.inf], "fit"],
        },
    }
    candidate = fit_heat_capacity_candidate(
        [records[name] for name in CP], model, normalization_basis=BASIS,
        optimizer_backend="least-squares", parameter_scales={"symbolic_quartic": {"q": 1.}},
        provenance={"phase": "FCC_A1", "endmember": ["AL", "VA"], "P_Pa": 101325,
                    "parent_manifest_sha256": digest(files[Path("parent-manifest.json")][1]),
                    "source_sha256": {name.as_posix(): digest(files[Path("inputs") / name][1])
                                      for name in (*CP, *INPUTS)}},
    )
    save_candidate(candidate, out / "fcc-quartic", model_equations=(
        r"$C_{p,q}=C_{p,0}+q_*(T/T_*)^4$; only $q_*\geq 0$ is fitted, with $T_*=933.25$ K."
        "\n" + r"$\|\mathbf r\|_2=(\sum_i[(C_{p,q}(T_i)-C_i)/C_i]^2)^{1/2}$."
        "\nFull baseline and reference equations are in the assessment report."
    ))
    returned = candidate.to_dict()
    if returned["outcome"] != "converged" or Counter(candidate_rows(returned)) != Counter(rows):
        raise ValueError("The quartic fit did not converge on the declared observations.")
    amplitude = returned["coefficients"]["symbolic_quartic"]["q"]
    t, observed, _ = map(np.asarray, zip(*rows, strict=True))
    response = (t / HIGH)**4 / observed
    closed_form = max(0., float(response @ ((observed - baseline(t)) / observed) / (response @ response)))
    np.testing.assert_allclose(amplitude, closed_form, atol=1e-6, rtol=0)
    np.testing.assert_allclose(candidate.predictions, baseline(t) + correction(t, amplitude)[3], rtol=3e-11)
    return amplitude, closed_form, float(candidate.objective_value)


def compare_cp_holdouts(out, records, curves):
    import matplotlib.pyplot as plt

    results, rows = {}, []
    fig, axes = plt.subplots(2, 2, figsize=(12, 7))
    for column, (label, (pressure, sources)) in enumerate(HOLDOUTS.items()):
        ax, residual = axes[:, column]
        blocks = []
        for name, count in sources:
            path = HOLDOUT_PATHS[name]
            t, y = data(records, path, "CPM", ["FCC_A1"], pressure, count=count)
            validation = records[path]
            if (validation["source"]["units"] != "J/(mol Al K)"
                    or validation["solver"]["sublattice_configurations"] != [["AL", "VA"]]
                    or validation["solver"]["sublattice_site_ratios"] != [1, 1]):
                raise ValueError(f"Unexpected holdout basis: {path}")
            blocks.append((t, y))
            ax.scatter(t, y, s=16, label="Open circles" if "open-circle" in name else
                       ("Crosses" if "cross" in name else "Digitized observations"),
                       marker="x" if "cross" in name else "o", color="black")
            for case, curve in curves.items():
                predicted = curve(t)
                residual.scatter(t, predicted-y, s=12, color=STYLES[case][:2], alpha=.65)
                rows.extend((label, name, pressure, case, *row)
                            for row in zip(t, y, predicted, predicted-y, strict=True))
        t, y = (np.concatenate(values) for values in zip(*blocks, strict=True))
        results[label] = {case: metrics(y, curve(t)) for case, curve in curves.items()}
        grid = np.linspace(t.min(), t.max(), 250)
        for case, curve in curves.items():
            ax.plot(grid, curve(grid), STYLES[case], label=case)
        ax.set(title=label, ylabel="Cp (J/mol Al/K)")
        ax.legend(fontsize=8)
        residual.axhline(0, color="0.5", lw=.6)
        residual.set(xlabel="Temperature (K)", ylabel="Predicted − observed")
    fig.tight_layout()
    fig.savefig(out / "cp-holdouts.png", dpi=150)
    plt.close(fig)
    write_csv(out / "cp-holdouts.csv", ("source", "series", "P_Pa", "curve", "T_K",
              "observed_J_mol_K", "predicted_J_mol_K", "residual_J_mol_K"), rows)
    return results


EQUATIONS = (
    r"C_v=3R\left[wT^3/(T^2+\theta_A^2)^{3/2}+(1-w)E(\theta_E/T)\right]+\gamma_eT,\quad"
    r"E(x)=x^2e^{-x}/(1-e^{-x})^2",
    r"D_S=TV_mB_S\alpha_V^2,\quad C_{p,0}=C_v+\frac{2D_S}{1+\sqrt{1+4D_S/C_v}},\quad B_T=B_SC_v/C_{p,0}",
    r"s(x)=3x^2-2x^3,\quad x=(T-T_{\rm low})/(T_{\rm high}-T_{\rm low}),\quad"
    r"\alpha_V=(1-s)3\alpha_{\rm KS}+s A'(T)",
    r"A(T)=aT+bT^2/2+cT^3/3-d/T,\quad V_{\rm Lu}(T)=V_0e^{A(T)},\quad"
    r"V_m(T)=V_{\rm Lu}(320\,{\rm K})\exp\left(\int_{320\,{\rm K}}^T\alpha_V(u)\,du\right)",
    r"\bar T=\min(T,T_*),\quad C_{p,q}(T)=C_{p,0}(\bar T)+q_*(\bar T/T_*)^4,\quad q_*\geq0",
    r"\|\mathbf{r}\|_2=\left\{\sum_{i=1}^{337}\left[(C_{p,q}(T_i)-C_i)/C_i\right]^2\right\}^{1/2}",
    r"H_0(T)=\int_{T_0}^T C_{p,0}(\min(u,T_*))\,du,\quad"
    r"S_0(T)=S_{\rm CODATA}(T_0)+\int_{T_0}^T C_{p,0}(\min(u,T_*))/u\,du",
    r"\Delta H=q_*\left[(\bar T^5-T_0^5)/(5T_*^4)+(T-\bar T)\right],\quad"
    r"\Delta S=q_*\left[(\bar T^4-T_0^4)/(4T_*^4)+\ln(T/\bar T)\right]",
    r"G_q=(H_0+\Delta H)-T(S_0+\Delta S),\quad"
    r"\Delta H_{\rm fus}(T_*)=H_{\rm liquid}(T_*)-(H_0(T_*)+\Delta H(T_*))",
    r"G_{\rm liquid}=G_E-\gamma T^2/2+h_0-Ts_0-RT\ln(1+\exp[-\Delta G_d/(RT)]),\quad"
    r"\Delta G_d=A_{\rm liq}-BT+CT\ln(T/1\,{\rm K})",
    r"G_E=\frac{3}{2}R\theta_E+3RT\ln(1-\exp[-\theta_E/T]),\quad"
    r"G_{\rm Bigdeli}=G_E+\sum_n c_nT^n+LT+MT\ln(T/1\,{\rm K})",
    r"H=G-TG',\qquad S=-G',\qquad C_p=-TG''",
)


def report(out, summary):
    from matplotlib.mathtext import math_to_image

    def image(name):
        encoded = b64encode((out / name).read_bytes()).decode()
        return f'<figure><img alt="{name}" src="data:image/png;base64,{encoded}"></figure>'

    displays = []
    for equation in EQUATIONS:
        stream = BytesIO()
        math_to_image(f"${equation}$", stream, format="svg", dpi=150)
        encoded = b64encode(stream.getvalue()).decode()
        displays.append(f'<img class="equation" alt="{escape(equation, quote=True)}" '
                        f'src="data:image/svg+xml;base64,{encoded}">')
    headers = ("Case", "q* (J/mol·K)", "FCC Cp at 933.25 K", "Ditmars DH RMSE (J/mol)",
               "McDonald DH RMSE (J/mol)", "Fusion residual (J/mol)", "Gliq−Gfcc at ITS-90 (J/mol)")
    rows = [f"<tr><td>{name}</td>" + "".join(f"<td>{x:.4g}</td>" for x in (
        result["q_J_mol_K"], result["endpoint_Cp"], result["Ditmars_rmse_J_mol"],
        result["McDonald_rmse_J_mol"], result["fusion_residual_J_mol"], result["crossing_residual_J_mol"],
    )) + "</tr>" for name, result in summary["cases"].items()]
    observed = summary["measured_endpoint_Cp_J_mol_K"]
    fit, endpoint = (summary["cases"][case] for case in (FIT, ENDPOINT))
    hot = summary["cp_fit_rows"]["temperature"]["600 K and above"]
    kramer = summary["cp_independent_holdouts"]["Kramer–Nölting"]
    html = [
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>FCC Al solid-side quartic review</title>',
        '<style>body{max-width:1150px;margin:2em auto;padding:0 1em;font:16px system-ui}'
        'img{display:block;max-width:100%;margin:1em 0}th,td{padding:.3em .5em;border:1px solid #bbb}'
        'table{border-collapse:collapse}pre{white-space:pre-wrap}</style>',
        "<h1>FCC Al solid-side quartic sensitivity</h1>",
        "<p>Detached assessment. Only q* was optimized; the frozen and endpoint-matched cases are "
        f"all-fixed evaluations. The measured Schmidt solid Cp is {observed:.2f} J/(mol Al·K) at 933.25 K. "
        "The liquid shape and reference offsets are held fixed. No XML export or pressure correction.</p>",
        "<table><tr>" + "".join(f"<th>{column}</th>" for column in headers) + "</tr>" + "".join(rows) + "</table>",
        f"<p>The quartic fit closes {100*fit['q_J_mol_K']/endpoint['q_J_mol_K']:.1f}% of the endpoint gap. "
        "It improves Ditmars and reduces the absolute fusion residual, but does not meet the "
        f"reported ±{summary['fusion_reported_plus_minus_J_mol']:.0f} J/mol interval or preserve the exact "
        "parent crossing with the liquid fixed. The endpoint-matched case further improves the drop "
        f"enthalpy RMSEs, but increases hot-solid Cp RMSE from {hot[BASE]['rmse']:.3f} to {hot[ENDPOINT]['rmse']:.3f} "
        f"and Kramer–Nölting RMSE from {kramer[BASE]['rmse']:.3f} to {kramer[ENDPOINT]['rmse']:.3f} J/(mol Al·K). "
        "This supports a modest detached correction; it does not support enforcing the Schmidt endpoint.</p>",
        "<h2>Equations and reference conventions</h2>", *displays,
        "<p>T, mode temperatures, blend knots and references are in K; T* = 933.25 K and T₀ = 298.15 K. "
        "G and H are J/mol Al; S, heat capacities, R=8.3145 and q* are J/(mol Al·K); "
        "w is dimensionless and γ, γₑ are J/(mol Al·K²). Vₘ is m³/mol Al, Bₛ and Bₜ are Pa, and α is K⁻¹. "
        "A(T) is dimensionless. Below 298.15 K use PCHIP of Kröger–Swenson expansivity; blend to Lu "
        "over 298.15–320 K and use Lu above. Bₛ is linear between Kamm–Alers and Gerlich–Fisher rows "
        "with a 293–300 K smoothstep blend, the extrapolated 0 K anchor below 20 K, and last-segment slope "
        "beyond 925 K. The numerical solid range is 7.152–933.25 K, extended to the ITS-90 crossing "
        "by holding Cp constant for 0.223 K. H₀(T₀)=0; S₀(T₀) uses the archived CODATA reference. "
        "The published-gap liquid has fixed Aₗᵢq and h₀ in J/mol Al, B, C and s₀ in J/(mol Al·K). "
        "Bigdeli cₙ are J/(mol Al·Kⁿ), L and M are J/(mol Al·K). Both benchmarks are at 1 bar, "
        "with Table 2 vacancy-subtracted and Table 1 the bulk companion. Below 298.15 K they use "
        "the analytic extension; above 933.25 K there is no scored solid candidate comparison.</p>",
        "<p>Equal fractional-residual weights (Cᵢ are reported CPM). The objective retains all 337 FCC "
        "observations and their original temperatures, 229 below 298.15 K. No synthetic points; q*=0 "
        "for the control and q*=33.40−Cp,0(T*) for the endpoint match. All other FCC parameters are fixed. "
        "Ditmars DH retains its 273.15 K FCC zero and McDonald its 298.15 K FCC zero. The Schmidt fusion "
        "value is checked at its reported temperature, independently of the ITS-90 crossing residual. "
        "Pochapsky is a vacuum-limit comparison with nominal pressure set to 0 Pa in the source record.</p>",
        image("cp-comparison.png"), image("enthalpy-comparison.png"), image("cp-holdouts.png"),
        "<h2>How to improve the fit</h2>",
        f"<ol><li>Resolve the hottest Ditmars difference: at {summary['Ditmars_hottest']['T_K']:.2f} K the "
        f"residual changes from {summary['Ditmars_hottest'][BASE]:+.1f} to {summary['Ditmars_hottest'][FIT]:+.1f} "
        f"J/mol, then changes sign to {summary['Ditmars_hottest'][ENDPOINT]:+.1f} J/mol when the Cp endpoint is forced. "
        "Use independent high-temperature drop "
        "calorimetry sharing Ditmars's calibrated measurement window, and test any proposed shape "
        "against both the full Ditmars series and the separately referenced McDonald drops. Recheck "
        "Schmidt fusion and the ITS-90 Gibbs crossing before changing liquid offsets.</li>",
        "<li>Resolve source disagreement in the steepest segment: independently measure solid Cp above "
        "900 K with controlled purity, atmosphere and temperature calibration. Compare with the "
        "Kramer–Nölting and Pochapsky holdouts and distinguish bulk excess from partial melting or "
        "shared resistivity reductions.</li>",
        f"<li>Measure adiabatic modulus and expansivity above 925 K. The best fit still misses the Schmidt "
        f"solid endpoint by {observed-fit['endpoint_Cp']:.2f} J/(mol Al·K). The independent thermoelastic "
        "data would help separate residual anharmonic "
        "heat capacity from the dilation extrapolation. Retain the original cold Cp rows and both "
        "Bigdeli branches as checks on any revised model.</li></ol>",
        "<h2>Numerical evidence and provenance</h2><pre>" +
        escape(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False)) + "</pre></html>",
    ]
    (out / "report.html").write_text("\n".join(html), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("datasets", "energy-parent", "output-dir"):
        parser.add_argument(f"--{argument}", required=True, type=Path)
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir()
    marker = out / ".incomplete"
    marker.touch()
    files, records = copy_inputs(out, args.energy_parent, args.datasets)
    snapshot = json.loads((out / "parent" / PARENT_CANDIDATE).read_bytes())
    joint = json.loads((out / "parent/summary.json").read_bytes())
    terms = snapshot["coefficients"]["symbolic"]
    if terms != joint["coefficients"]["FCC_shape"] or snapshot["provenance"]["normalization_basis"] != BASIS:
        raise ValueError("Unexpected FCC baseline definitions or basis")
    rows = candidate_rows(snapshot)
    archived = Counter((t, y, records[name]["reference"]) for name in CP
                       for t, y in zip(*ordinates(records[name], "CPM"), strict=True))
    if Counter(rows) != archived:
        raise ValueError("FCC observations differ from the validated source records")
    t_fit, _, _ = map(np.asarray, zip(*rows, strict=True))
    inputs = DilationInputs(out / "inputs")
    baseline = partial(fcc_cp, inputs=inputs, terms=terms)
    np.testing.assert_allclose(baseline(t_fit), snapshot["predictions"], rtol=3e-11)
    amplitude, exact, objective = fit_amplitude(out, records, rows, snapshot, baseline, files)
    melt_t, melt_value = data(records, FREEZING, "FREEZING_T", ["FCC_A1", "LIQUID"], 101325,
                              count=1, disabled=True)
    fusion_t, fusion_h = data(records, FUSION, "DH-FCC_A1-LIQUID", ["FCC_A1", "LIQUID"], 101325,
                              count=1, disabled=True)
    melting = melt_value.item()
    if melt_t.item() != melting or melting != joint["melting_ITS90_K"] or fusion_t.item() != HIGH:
        raise ValueError("Expected distinct archived freezing and calorimetric temperatures")
    fusion = fusion_h.item()
    parent_fcc = partial(fcc_properties, cp=baseline, knots=np.r_[inputs.knots, HIGH],
                         s298=joint["coefficients"]["FCC_S298_J_mol_K"], melting=melting)
    published = joint["liquid_cases"][PUBLISHED]
    offsets = {name: published[name] for name in ("offset_h", "offset_s")}
    liquid = partial(shifted, shape=partial(liquid_shape, **joint["coefficients"]["liquid_shapes"][PUBLISHED]),
                     **offsets)
    endpoint = next(y for t, y, _ in rows if t == HIGH)
    amplitudes = {BASE: 0., FIT: amplitude, ENDPOINT: float(endpoint - baseline(HIGH))}
    curves, enthalpy, cases, properties = {}, {}, {}, []
    grid = np.unique(np.r_[t_fit, np.linspace(LOW, HIGH, 601), T_REF, HIGH, melting])
    base_grid = np.asarray(parent_fcc(grid))
    for label, q in amplitudes.items():
        def evaluate(t, q=q):
            return np.asarray(parent_fcc(t)) + np.asarray(correction(t, q))

        curves[label] = lambda t, q=q: baseline(t) + correction(t, q)[3]
        enthalpy[label] = lambda t, ref, evaluate=evaluate: evaluate(t)[1] - evaluate(ref)[1]
        hc, sc = correction(melting, q)[1:3]
        for divisor, expected in ((lambda t: 1., hc), (lambda t: t, sc)):
            value = quad(lambda t: correction(t, q)[3] / divisor(t), T_REF, melting, points=[HIGH])[0]
            np.testing.assert_allclose(value, expected, atol=1e-9, rtol=0)
        properties.extend((label, t, *row) for t, row in zip(
            grid, (base_grid + np.asarray(correction(grid, q))).T, strict=True))
        f_pred = float(liquid(HIGH)[1] - evaluate(HIGH)[1])
        g_gap = float(liquid(melting)[0] - evaluate(melting)[0])
        cases[label] = {
            "q_J_mol_K": q, "endpoint_Cp": float(curves[label](HIGH)),
            "fusion_J_mol": f_pred, "fusion_residual_J_mol": f_pred - fusion,
            "crossing_residual_J_mol": g_gap,
            "entropy_only_recross_delta_S_liquid_J_mol_K_not_applied": g_gap / melting,
            "max_Cp_change_below_100_K": float(np.max(correction(t_fit[t_fit < 100], q)[3])),
        }
    np.testing.assert_allclose(cases[BASE]["fusion_residual_J_mol"], published["fusion_residual_J_mol"], atol=1e-7)
    np.testing.assert_allclose(cases[BASE]["crossing_residual_J_mol"], 0., atol=1e-8)
    holdouts = compare_cp_holdouts(out, records, curves)
    bench_cp, bench_h = bigdeli_curves(out / "inputs")
    cp = cp_review(out, rows, {**curves, **bench_cp}, styles=STYLES, primary=FIT,
                   panels=(("Full range", LOW, HIGH), ("Below 100 K", LOW, 100.), ("Near melt", 850., HIGH)))
    dh = enthalpy_review(out, records, {**enthalpy, **bench_h}, curves, inputs,
                         styles=STYLES, checked=tuple(curves))
    for case, result in cases.items():
        for source in DH:
            result[f"{source}_rmse_J_mol"] = 1000 * dh[source]["metrics"][case]["rmse"]
    ditmars, ref, _ = DH["Ditmars"]
    h_t, h_measured = ordinates(records[ditmars], "DH")
    hottest = int(np.argmax(h_t))
    write_csv(out / "fcc-properties.csv", ("curve", "T_K", "G_J_mol", "H_J_mol",
              "S_J_mol_K", "Cp_J_mol_K"), properties)
    summary = {
        "status": "detached unapproved FCC quartic sensitivity", "cases": cases,
        "fcc_fixed": joint["coefficients"]["FCC_shape"], "liquid_fixed": {
            **joint["coefficients"]["liquid_shapes"][PUBLISHED], **offsets,
        },
        "measured_endpoint_Cp_J_mol_K": endpoint, "measured_fusion_J_mol": fusion,
        "fusion_reported_plus_minus_J_mol": records[FUSION]["source"]["reported_plus_minus_J_per_mol_Al"],
        "fusion_temperature_K": HIGH, "melting_ITS90_K": melting,
        "Ditmars_hottest": {"T_K": float(h_t[hottest]), **{
            case: float(enthalpy[case](h_t[hottest], ref) - h_measured[hottest]) for case in cases
        }},
        "delta_q_check_J_mol_K": float(amplitude - exact), "relative_residual_norm": objective,
        "parent_relative_residual_norm": snapshot["objective"]["value"],
        "cp_fit_rows": cp, "cp_independent_holdouts": holdouts, "solid_DH": dh,
        "bigdeli": benchmark_details(out, records, t_fit),
        "source_sha256": {p.relative_to("inputs").as_posix(): digest(raw)
                          for p, (_, raw) in files.items() if p.parts[0] == "inputs"},
        "parent_manifest_sha256": digest(files[Path("parent-manifest.json")][1]),
        "versions": {name: version(name) for name in ("libreCalphad", "numpy", "scipy", "matplotlib")},
    }
    write_json(out / "summary.json", summary)
    report(out, summary)
    for path, (source, raw) in files.items():
        if source.read_bytes() != raw or (out / path).read_bytes() != raw:
            raise ValueError(f"Source changed during review: {path}")
    write_json(out / "manifest.json", {"status": summary["status"], "files": {
        p.relative_to(out).as_posix(): digest(p.read_bytes()) for p in sorted(out.rglob("*"))
        if p.is_file() and p != marker
    }})
    marker.unlink()
    verify_manifest(out)
    print(json.dumps(cases, indent=2))


if __name__ == "__main__":
    main()
