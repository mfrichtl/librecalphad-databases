"""Fit and review the detached FCC Al acoustic–Einstein plus dilation candidate."""

import argparse
from base64 import b64encode
from collections import Counter
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
import json
from pathlib import Path
from types import MappingProxyType

import numpy as np

from bigdeli_baseline import evaluate_bigdeli_fcc
from fcc_dilation import AL, HIGH, INPUTS, LOW, DilationInputs, acoustic_and_einstein, dilation_increment


R = 8.3145
FCC = AL / "non-equilibrium-thermochemical/FCC_A1"
CP = tuple(FCC / f"CPM/AL-CPM-FCC_A1-{name}.json" for name in (
    "DownieMartin1980-table-1", "GiauqueMeads1941-table-I", "Schmidt1970-table-2",
    *(f"Takahashi1989-table-1-series-{i}" for i in ("I", "II", "III", "IV", "V")),
))
DH = {
    "Ditmars": (FCC / "DH/AL-DH-FCC_A1-DitmarsPlintShukla1985-table-II.json", 273.15, 25),
    "McDonald": (FCC / "DH/AL-DH-FCC_A1-McDonald1967-table-III.json", 298.15, 16),
}
BIGDELI = {
    f"Bigdeli Table {n}": AL / f"evaluated/AL-GIBBS_MODEL_EINSTEIN_TEMPERATURE-FCC_A1-Bigdeli2019-table-{n}.json"
    for n in (2, 1)
}
FIT = "Dilation, refitted"
FIXED = "Dilation, parent coefficients fixed"
ACOUSTIC = "Acoustic + qT⁴"
EXPANDED = "Einstein + qT⁴"
STYLES = MappingProxyType(dict(zip(
    (FIT, FIXED, ACOUSTIC, EXPANDED, *BIGDELI), ("C0-", "C0:", "C1-", "C4-", "C2--", "C3-."), strict=True,
)))
CP_PANELS = (("Full range", LOW, HIGH), ("Below 100 K", LOW, 100))
STARTS_AND_BOUNDS = {
    "theta_A": (60.0, (10.0, 1000.0)),
    "theta_E": (300.0, (100.0, 1000.0)),
    "w": (0.25, (0.0, 1.0)),
    "gamma_e": (0.001, (0.0, np.inf)),
}

CV_DILATION_EQUATIONS = (
    "Cv = 3R[w T³/(T²+θA²)^(3/2) + (1−w) E(θE/T)] + γT, "
    "E(x) = x² exp(−x)/(1−exp(−x))²; R = 8.3145 J/(mol Al·K). "
    "θA and θE in K, w dimensionless, γ in J/(mol Al·K²), T in K. "
    "D_S = T V_m B_S α_V², B_T = B_S Cv/Cp, "
    "Cp = Cv + 2 D_S/(1+sqrt(1+4 D_S/Cv)). "
    "Cv, Cp and D_S in J/(mol Al·K), V_m in m³/mol Al, B_S and B_T in Pa, α_V in K⁻¹."
)
CV_EQUATION = (
    f"{CV_DILATION_EQUATIONS} "
    "Only θA, θE, w and γ are fitted; q=0. The fixed-coefficient comparison uses the saved "
    "acoustic θA, θE, w and γ with the same dilation inputs and q=0, without optimization. "
    "The fitted and fixed dilation curves are limited to 7.152–933.25 K."
)
INPUT_EQUATION = (
    "α_V = (1−s)·3α_KS + s·A′(T) in the 298.15–320 K blend, with "
    "s = 3x²−2x³ and x = (T−T_low)/(T_high−T_low). Use only 3α_KS below the blend "
    "(PCHIP of measured-source Table III smoothing), and only A′ above it. "
    "Lu: A(T)=aT+bT²/2+cT³/3−d/T, with fixed source coefficients in the input record. "
    "V_m(T)=V_Lu(320) exp(∫[320 to T] α_V(u)du), V_Lu=V0 exp(A), anchored at 101325 Pa. "
    "B_S is linear between source rows, blended with the same s over 293–300 K, "
    "with Kamm–Alers alone below and Gerlich–Fisher alone above. Use the 0 K extrapolated "
    "anchor below 20 K and continue the final Gerlich–Fisher slope above 925 K."
)
BIGDELI_EQUATIONS = (
    "Fixed Bigdeli at 1 bar: G = 3Rθ/2 + 3RT ln(1−exp(−θ/T)) + ∑c_n Tⁿ + LT + MT ln(T/1 K); "
    "H=G−T dG/dT, S=−dG/dT, Cp=−T d²G/dT². G and H in J/mol Al, "
    "S and Cp in J/(mol Al·K), c_n in J/(mol Al·Kⁿ), L and M in J/(mol Al·K). "
    "Table 2 / Al_II.TDB is vacancy-subtracted; Table 1 / Al_I.TDB is the bulk companion. "
    "The upper source branch takes precedence at its knot. Below 298.15 K the "
    "benchmark is an analytic extension. Neither breakpoint falls within the candidate range; "
    "superheated FCC and post-1200 K candidate deviations are unavailable. "
    "No optimization, pressure correction or supplementary ELEMENT AL offsets were applied."
)


def digest(data):
    return sha256(data).hexdigest()


def verify_manifest(directory):
    raw = (directory / "manifest.json").read_bytes()
    files = json.loads(raw)["files"]
    actual = {p.relative_to(directory).as_posix() for p in directory.rglob("*") if p.is_file()}
    if actual != {*files, "manifest.json"} or any(directory.rglob(".incomplete")):
        raise ValueError(f"Incomplete or unexpected content in {directory}")
    for name, expected in files.items():
        if digest((directory / name).read_bytes()) != expected:
            raise ValueError(f"Manifest hash mismatch: {directory / name}")
    return raw, files


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(rows)


def ordinates(record, output):
    t = np.asarray(record["conditions"]["T"], dtype=float)
    y = np.asarray(record["values"], dtype=float)
    if (
        record["output"] != output or record.get("disabled", False) or record["phases"] != ["FCC_A1"]
        or record["components"] != ["AL", "VA"] or record["conditions"]["P"] != 101325
        or record["solver"]["sublattice_configurations"] != [["AL", "VA"]]
        or record["solver"]["sublattice_site_ratios"] != [1, 1]
        or t.ndim != 1 or not np.all((LOW <= t) & (t <= HIGH))
        or y.shape != (1, len(t), 1) or not np.all(np.isfinite(y) & (y > 0))
    ):
        raise ValueError(f"Unexpected FCC Al {output} record: {record['reference']}")
    return t, y[0, :, 0]


def candidate_rows(snapshot):
    evidence = snapshot["provenance"]["evaluation"]
    rows = list(zip(evidence["temperature"], evidence["observed_Cp"], evidence["reference"], strict=True))
    if (len(rows) != 337 or evidence["retained_experimental_points"] != 337
            or evidence["synthetic"] != [False]*337 or sum(t < 298.15 for t, _, _ in rows) != 229):
        raise ValueError("Expected 337 original FCC Al observations, 229 below 298.15 K, no synthetic rows")
    return rows


def fit_candidate(records, acoustic, inputs, source_hashes, out):
    import symengine as se
    import sympy as sp
    from libreCalphad.fitting import fit_heat_capacity_candidate, save_candidate

    t, a, theta, w, gamma = sp.symbols("T theta_A theta_E w gamma_e")
    x = theta/t
    cv = 3*R*(w*(t**2/(t**2+a**2))**sp.Rational(3, 2) + (1-w)*x**2*sp.exp(-x)/(1-sp.exp(-x))**2) + gamma*t
    ds = inputs.symbolic_scale(t)
    expression = cv + 2*ds/(1+sp.sqrt(1+4*ds/cv))
    prior = acoustic["provenance"]
    prior_config = prior["model_configuration"]["symbolic"]
    prior_scaling = prior["parameter_scaling"]["parameters"]["symbolic"]
    parameters = {}
    scales = {}
    for name, (start, (lower, upper)) in STARTS_AND_BOUNDS.items():
        upper_evidence = upper if np.isfinite(upper) else {"kind": "nonfinite", "value": "Infinity"}
        if prior_config[name] != [start, [lower, upper_evidence], "fit"]:
            raise ValueError(f"Acoustic parent has unexpected start, bounds or mode for {name}")
        parameters[name] = [start, [lower, upper], "fit"]
        scales[name] = prior_scaling[name]["scale"]
    model = {"symbolic": {
        # The symbolic fitter takes an open lower and closed upper bound.
        "expression": se.sympify(expression), "temp_bounds": [float(np.nextafter(LOW, 0)), HIGH],
        **parameters,
    }}
    provenance = {
        "phase": "FCC_A1", "endmember": ["AL", "VA"], "site_ratios": [1, 1],
        "source_sha256": {p.as_posix(): source_hashes[p.as_posix()] for p in (*CP, *INPUTS)},
        "pressure": "Nominal near-ambient path indexed at 101325 Pa; no pressure correction.",
        "thermal_inputs": "PCHIP Table III Al expansivity, 298.15–320 K blend to Lu with 320 K volume anchor; "
                          "Kamm–Alers including its extrapolated 0 K where needed, 293–300 K blend to "
                          "Gerlich–Fisher, last-segment slope beyond 925 K.",
        "weights": "Equal pointwise fractional Cp residuals; no synthetic points.",
    }
    candidate = fit_heat_capacity_candidate(
        [records[p] for p in CP], model, normalization_basis=prior["normalization_basis"],
        optimizer_backend="least-squares", parameter_scales={"symbolic": scales}, provenance=provenance,
    )
    save_candidate(candidate, out / "fcc-dilation", model_equations=f"{CV_EQUATION}\n\n{INPUT_EQUATION}")
    snapshot = candidate.to_dict()
    if snapshot["outcome"] != "converged" or not snapshot["numerically_valid"]:
        raise ValueError("The detached dilation optimizer did not converge to a finite fit; candidate saved")
    return snapshot


def prior_models(acoustic, expanded):
    old = acoustic["coefficients"]["symbolic"]
    ee = expanded["coefficients"]
    einstein = {"theta_A": 1., "theta_E": ee["einstein"]["theta"], "w": 0., **ee["symbolic"]}
    return {ACOUSTIC: old, EXPANDED: einstein}


def parent_properties(t, terms):
    cv, enthalpy = acoustic_and_einstein(t, terms, R)
    return cv + terms["q"]*t**4, enthalpy + terms["q"]*t**5/5


def metrics(observed, predicted):
    error = predicted-observed
    return {"n": int(error.size), "rmse": float(np.sqrt(np.mean(error**2))),
            "bias": float(np.mean(error)), "max_abs": float(np.max(np.abs(error)))}


def cp_review(out, rows, cp_curves, *, styles=STYLES, primary=FIT, panels=CP_PANELS):
    import matplotlib.pyplot as plt

    t, y, source = map(np.asarray, zip(*rows, strict=True))
    prediction = {label: curve(t) for label, curve in cp_curves.items()}
    groups = {
        "All 337 rows": np.full(t.shape, True),
        "Below 60 K": t < 60, "60–100 K": (60 <= t) & (t < 100),
        "Below 298.15 K": t < 298.15, "298.15–600 K": (298.15 <= t) & (t < 600),
        "400–600 K": (400 <= t) & (t < 600), "600 K and above": t >= 600,
        "850–900 K": (850 <= t) & (t <= 900), "Schmidt solid at 933.25 K": t == HIGH,
    }
    by_source = {label: source == label for label in sorted(set(source))}
    by_source["Takahashi (five series)"] = np.char.startswith(source, "Takahashi")
    write_csv(out / "cp-observations.csv",
              ("T_K", "source", "observed_Cp", "curve", "predicted_Cp", "residual", "analytic_extension"),
              ((temp, ref, obs, name, cp, cp-obs, temp < 298.15 if name in BIGDELI else "")
               for name, values in prediction.items() for temp, ref, obs, cp in zip(t, source, y, values, strict=True)))
    grids = []
    fig, axes = plt.subplots(2, len(panels), figsize=(6.5*len(panels), 8), squeeze=False)
    for column, (title, lower, upper) in enumerate(panels):
        ax, residual = axes[:, column]
        grid = np.unique(np.r_[np.linspace(lower, upper, 601), np.clip(298.15, lower, upper)])
        selected = (lower <= t) & (t <= upper)
        for name, curve in cp_curves.items():
            values = curve(grid)
            style = styles[name]
            ax.plot(grid, values, style, label=name)
            residual.scatter(t[selected], (prediction[name]-y)[selected], s=9, alpha=.6, color=style[:2])
            grids.extend((title, name, temp, cp, temp < 298.15 if name in BIGDELI else "")
                         for temp, cp in zip(grid, values, strict=True))
        ax.scatter(t[selected], y[selected], color="black", alpha=.65, s=12, label="Calorimetry", zorder=3)
        ax.set(title=title, ylabel="Cp (J/mol Al/K)")
        ax.legend(fontsize=7)
        residual.axhline(0, linewidth=.6, color="0.5")
        residual.set(xlabel="Temperature (K)", ylabel="Predicted − observed (J/mol Al/K)")
    fig.tight_layout()
    fig.savefig(out / "cp-comparison.png", dpi=150)
    plt.close(fig)
    write_csv(out / "cp-plot-grid.csv", ("panel", "curve", "T_K", "Cp", "analytic_extension"), grids)
    return {
        "temperature": {label: {name: metrics(y[m], values[m]) for name, values in prediction.items()}
                        for label, m in groups.items()},
        "source": {label: {name: metrics(y[m], values[m]) for name, values in prediction.items()}
                   for label, m in by_source.items()},
        "candidate_minus_bigdeli": {
            name: {label: metrics(prediction[name][m], prediction[primary][m]) for label, m in groups.items()}
            for name in BIGDELI
        },
    }


def integrated_dilation(inputs, terms, temperatures, reference, *, scale_at=None):
    """Integrate the dilation increment by quadrature split at input knots."""
    nodes, weights = np.polynomial.legendre.leggauss(12)
    lower = min(reference, temperatures.min())
    upper = max(reference, temperatures.max())
    knots = inputs.knots[(lower < inputs.knots) & (inputs.knots < upper)]
    edges = np.unique(np.r_[temperatures, reference, knots])
    half = np.diff(edges)/2
    t = (edges[:-1]+half)[:, None] + half[:, None]*nodes
    _, h = acoustic_and_einstein(temperatures, terms, R)
    cv_nodes, _ = acoustic_and_einstein(t, terms, R)
    scale = inputs.evaluate(t)[-1] if scale_at is None else scale_at(t)
    integral = np.r_[0., np.cumsum(half*(dilation_increment(cv_nodes, scale) @ weights))]
    return (h - acoustic_and_einstein(reference, terms, R)[1]
            + integral[np.searchsorted(edges, temperatures)] - integral[np.searchsorted(edges, reference)])


def enthalpy_review(out, records, enthalpy_curves, cp_curves, inputs, *, styles=STYLES, checked=(FIT, FIXED)):
    import matplotlib.pyplot as plt
    from scipy.integrate import quad

    fig, axes = plt.subplots(2, 2, figsize=(13, 7))
    results, points, grids, checks = {}, [], [], []
    for column, (source, (path, reference, count)) in enumerate(DH.items()):
        record = records[path]
        t, y = ordinates(record, "DH")
        provenance = record["source"]
        if (len(t) != count or provenance["reference_temperature_K"] != reference
                or provenance["reference_phase"] != "FCC_A1" or provenance["units"] != "J/mol Al"):
            raise ValueError(f"Unexpected {source} FCC enthalpy reference or count")
        ax, residual = axes[:, column]
        grid = np.linspace(t.min(), t.max(), 201)
        results[source] = {"reference_K": reference, "pressure_metadata": provenance["pressure"], "metrics": {}}
        for label, curve in enthalpy_curves.items():
            values = curve(t, reference)/1000
            line = curve(grid, reference)/1000
            results[source]["metrics"][label] = metrics(y/1000, values)
            ax.plot(grid, line, styles[label], label=label)
            residual.scatter(t, values-y/1000, s=12, color=styles[label][:2], alpha=.65)
            points.extend((source, label, reference, temp, obs/1000, pred, pred-obs/1000)
                          for temp, obs, pred in zip(t, y, values, strict=True))
            grids.extend((source, label, reference, temp, pred) for temp, pred in zip(grid, line, strict=True))
        for label in checked:
            for temp in (t.min(), t.max()):
                knots = inputs.knots[(reference < inputs.knots) & (inputs.knots < temp)]
                total = quad(lambda x: cp_curves[label](x).item(), reference, temp, points=knots, epsabs=1e-8)[0]
                separate = enthalpy_curves[label](np.array([temp]), reference)[0]
                checks.append((source, label, reference, temp, total, separate, separate-total))
        ax.scatter(t, y/1000, s=13, color="black", label="Measured", zorder=3)
        ax.set(title=f"{source}; FCC at {reference} K", ylabel="ΔH (kJ/mol Al)")
        ax.legend(fontsize=7)
        residual.axhline(0, linewidth=.6, color="0.5")
        residual.set(xlabel="Temperature (K)", ylabel="Predicted − observed (kJ/mol Al)")
    np.testing.assert_allclose([row[-1] for row in checks], 0., atol=1e-7, rtol=0)
    fig.tight_layout()
    fig.savefig(out / "enthalpy-comparison.png", dpi=150)
    plt.close(fig)
    columns = ("source", "curve", "reference_K", "T_K")
    write_csv(out / "enthalpy-observations.csv", columns + ("observed_kJ_mol", "predicted_kJ_mol", "residual_kJ_mol"), points)
    write_csv(out / "enthalpy-plot-grid.csv", columns + ("predicted_kJ_mol",), grids)
    write_csv(out / "enthalpy-quadrature.csv",
              columns + ("integrated_Cp_J_mol", "separate_DH_J_mol", "difference_J_mol"), checks)
    return results


def benchmark_details(out, records, temperatures):
    evidence = {}
    rows = []
    for name, path in BIGDELI.items():
        source = records[path]["source"]
        knot = source["breakpoint_K"]
        boundaries = np.array([np.nextafter(knot, 0), knot, np.nextafter(knot, np.inf)])
        for scope, t in (
            ("reported Cp temperatures", temperatures), ("source knot probes", boundaries),
            ("analytic extension probes", np.array([np.nextafter(298.15, 0), 298.15])),
        ):
            result = evaluate_bigdeli_fcc(out / "inputs" / path, t)
            rows.extend((name, scope, *row) for row in zip(*result.values(), strict=True))
            if scope == "source knot probes":
                if result["branch"].tolist() != ["lower", "upper", "upper"]:
                    raise ValueError(f"Unexpected Bigdeli breakpoint convention: {name}")
                jumps = {key: float(result[key][1]-result[key][0]) for key in list(result)[3:]}
        supplement = source["supplement"]
        evidence[name] = {
            "pressure_Pa": 100000, "theta_E_K": records[path]["values"][0][0][0],
            "breakpoint_K": knot, "upper_bound_K": source["upper_bound_K"],
            "analytic_extension_below_K": supplement["function_and_theta_lower_K"],
            "supplement_member": supplement["member"], "supplement_sha256": supplement["member_sha256"],
            "energy_reference": source["energy_reference"],
            "branches": {key: supplement[key] for key in ("lower", "upper")},
            "upper_minus_lower_limit": jumps,
        }
    write_csv(out / "bigdeli-raw.csv", ("benchmark", "scope", *result), rows)
    return evidence


def bigdeli_curves(source_root):
    """Fixed 1-bar Cp and same-reference enthalpy curves for both supplements."""
    cp, h = {}, {}
    for name, path in BIGDELI.items():
        def benchmark(t, path=path):
            return evaluate_bigdeli_fcc(source_root / path, np.atleast_1d(t))

        cp[name] = lambda t, benchmark=benchmark: benchmark(t)["CPM_J_per_mol_K"]
        h[name] = lambda t, ref, benchmark=benchmark: benchmark(t)["HM_J_per_mol"]-benchmark(ref)["HM_J_per_mol"][0]
    return cp, h


def model_curves(snapshot, parents, inputs, out):
    fitted = snapshot["coefficients"]["symbolic"]
    if set(fitted) != {"theta_A", "theta_E", "w", "gamma_e"}:
        raise ValueError("Expected four named Cv coefficients and no fitted dilation parameter")

    def dilated_cp(t, terms, **options):
        cv, _ = acoustic_and_einstein(t, terms, R)
        return cv + dilation_increment(cv, inputs.evaluate(t, **options)[-1])

    cp = {FIT: lambda t: dilated_cp(t, fitted), FIXED: lambda t: dilated_cp(t, parents[ACOUSTIC])}
    h = {
        FIT: lambda t, ref: integrated_dilation(inputs, fitted, t, ref),
        FIXED: lambda t, ref: integrated_dilation(inputs, parents[ACOUSTIC], t, ref),
    }
    for name, terms in parents.items():
        cp[name] = lambda t, terms=terms: parent_properties(t, terms)[0]
        h[name] = lambda t, ref, terms=terms: parent_properties(t, terms)[1]-parent_properties(ref, terms)[1]
    bigdeli_cp, bigdeli_h = bigdeli_curves(out / "inputs")
    cp.update(bigdeli_cp)
    h.update(bigdeli_h)
    return cp, h, dilated_cp


def check_dilation(out, t, cv, cp, inputs, fitted, dilated_cp):
    v, alpha, modulus, scale = inputs.evaluate(t)
    bt = modulus*cv/cp
    identity_error = cp-cv - t*v*bt*alpha**2
    np.testing.assert_allclose(identity_error, 0., rtol=0, atol=2e-14)
    flat_cold = dilated_cp(t, fitted, flat_cold=True)
    flat_hot = dilated_cp(t, fitted, flat_hot=True)
    coverage = np.select(
        [t < 20, t > 925], ["uses extrapolated 0 K anchor", "continued above 925 K"],
        default="between in-range tabulated knots",
    )
    write_csv(out / "dilation-inputs.csv", (
        "T_K", "Vm_m3_mol", "alphaV_K_inv", "Bs_Pa", "Bt_Pa", "Ds_J_mol_K",
        "Cv_J_mol_K", "Cp_J_mol_K", "Cp_flat_cold_J_mol_K", "Cp_flat_hot_J_mol_K", "modulus_coverage",
    ), zip(t, v, alpha, modulus, bt, scale, cv, cp, flat_cold, flat_hot, coverage, strict=True))
    return {
        "fixed_at_fitted_coefficients": True,
        "identity_max_abs_error_J_mol_K": float(np.max(np.abs(identity_error))),
        "fit_rows_by_modulus_coverage": dict(Counter(coverage.tolist())),
        "hot_modulus_slope_Pa_per_K": float(inputs.hot_slope),
        "cold_hold_max_abs_Cp_change_J_mol_K": float(np.max(np.abs(flat_cold-cp))),
        "hot_hold_max_abs_Cp_change_J_mol_K": float(np.max(np.abs(flat_hot-cp))),
        "schmidt_933_25_K_Cp_J_mol_K": float(cp[t == HIGH].item()),
        "schmidt_flat_hot_Cp_J_mol_K": float(flat_hot[t == HIGH].item()),
    }


def report(out, summary):
    def paragraph(text):
        return f"<p>{escape(text)}</p>"

    def table(header, data):
        def row(values, tag):
            return "<tr>" + "".join(f"<{tag}>{escape(str(x))}</{tag}>" for x in values) + "</tr>"

        return "<table>" + row(header, "th") + "".join(row(values, "td") for values in data) + "</table>"

    def detail(title, obj):
        return f"<details><summary>{escape(title)}</summary><pre>{escape(json.dumps(obj, indent=2))}</pre></details>"

    labels = list(STYLES)
    parts = [
        "<h1>FCC aluminum: acoustic–Einstein with thermal dilation</h1>",
        paragraph("Detached, unapproved assessment. Same 337 independently selected experimental Cp rows "
                  "as the acoustic and expanded parents, including all 229 below 298.15 K. "
                  "No change to reported temperatures, pressure conventions or mole-of-Al normalization."),
        "<h2>Equations and comparison conventions</h2>", paragraph(CV_EQUATION),
        paragraph("Q = sqrt(sum(((Cp_model−Cp_observed)/Cp_observed)^2)); bounded TRF, linear loss and "
                  "equal fractional-residual weights. Starting values, physical bounds and named scales for "
                  "the four retained coefficients match the acoustic fit. Only experimental CPM enters Q."),
        paragraph(INPUT_EQUATION),
        paragraph("The Kamm–Alers input uses the validated bulk modulus reductions of 79.35 and "
                  "77.97 GPa at 40 and 180 K, respectively. The expansivity uses reported "
                  "Kroeger–Swenson Table III values rather than evaluating Table II coefficients."),
        paragraph("The alternate flat continuations in the sensitivity detail hold the 20 and 925 K values; "
                  "no optimization of any thermoelastic input or alternate continuation."),
        paragraph("Parent curves use Cp=Cv+qT⁴ with their saved coefficients; the expanded Einstein "
                  "parent has w=0. q is in J/(mol Al·K⁵). There is no parent refit. "
                  "For the fitted and fixed dilation curves, ΔH=H_v(T)−H_v(T_ref)+∫[T_ref to T](Cp−Cv)dT, "
                  "with H_v=3R[w(s_A−θA)²/s_A+(1−w)θE/(exp(θE/T)−1)]+γT²/2, s_A=sqrt(T²+θA²). "
                  "For the parents, add the difference of qT⁵/5 to the H_v increment. "
                  "Enthalpies are in J/mol Al, with no fitted offsets."),
        paragraph(BIGDELI_EQUATIONS),
        detail("Fixed Bigdeli coefficients, reference flags and branch jumps", summary["bigdeli"]),
        detail("Fit, source hashes and thermoelastic sensitivity", summary["fit"]),
        "<h2>Heat capacity against reported rows</h2>",
        paragraph("RMSE in J/(mol Al·K). All comparison predictions are lines; measurement and residual "
                  "markers are unconnected. Bigdeli below 298.15 K is an analytic extension."),
        table(["Range", "Rows", *labels], ((name, group[FIT]["n"], *(f"{group[l]['rmse']:.4f}" for l in labels))
                                         for name, group in summary["cp"]["temperature"].items())),
        detail("Cp by source, temperature and candidate-versus-Bigdeli diagnostics", summary["cp"]),
        "<h2>Independent solid enthalpy checks</h2>",
        paragraph("RMSE in kJ/mol Al. Each source retains its FCC reference temperature and nominal "
                  "pressure metadata; no enthalpy points or fusion constraints entered the fit."),
        table(["Source", "FCC reference (K)", "Rows", *labels], (
            (name, group["reference_K"], group["metrics"][FIT]["n"],
             *(f"{group['metrics'][l]['rmse']:.4f}" for l in labels)) for name, group in summary["enthalpy"].items()
        )),
        detail("Enthalpy by source, including signed bias and pressure provenance", summary["enthalpy"]),
        paragraph(summary["interpretation"]),
    ]
    for filename in ("cp-comparison.png", "enthalpy-comparison.png"):
        png = b64encode((out / filename).read_bytes()).decode("ascii")
        parts.append(f'<img alt="{filename}" src="data:image/png;base64,{png}">')
    (out / "report.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>FCC Al dilation</title>'
        '<style>body{max-width:1200px;margin:2em auto;font:16px system-ui}img{width:100%}'
        'th,td{padding:.4em;border:1px solid #aaa}pre{white-space:pre-wrap}</style>'
        + "\n".join(parts) + "</html>\n", encoding="utf-8",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("datasets", "acoustic-parent", "joint-parent", "output-dir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    out = args.output_dir
    parents = {}
    parent_hashes = {}
    parent_files = []
    for label, path, candidate_path in (
        (ACOUSTIC, args.acoustic_parent, "fcc-acoustic/candidate.json"),
        (EXPANDED, args.joint_parent, "fcc-expanded/candidate.json"),
    ):
        raw, manifest = verify_manifest(path)
        candidate_bytes = (path / candidate_path).read_bytes()
        if digest(candidate_bytes) != manifest[candidate_path]:
            raise ValueError(f"Parent candidate changed during verification: {path}")
        parents[label] = json.loads(candidate_bytes)
        parent_hashes[label] = {"manifest": digest(raw), "candidate": digest(candidate_bytes)}
        parent_files.append(manifest)
    acoustic, expanded = parents[ACOUSTIC], parents[EXPANDED]
    if (any(s["outcome"] != "converged" or not s["numerically_valid"]
            or s["provenance"]["gas_constant_J_per_mol_K"] != R for s in parents.values())
            or acoustic["provenance"]["normalization_basis"] != expanded["provenance"]["normalization_basis"]
            or candidate_rows(acoustic) != candidate_rows(expanded)):
        raise ValueError("The two parent runs must provide matched, valid experimental rows and basis")

    sources = {p: (args.datasets / p).read_bytes()
               for p in (*CP, *(entry[0] for entry in DH.values()), *BIGDELI.values(), *INPUTS)}
    hashes = {p.as_posix(): digest(raw) for p, raw in sources.items()}
    for p in set(sources) - set(INPUTS):
        if any(m[(Path("inputs") / p).as_posix()] != hashes[p.as_posix()] for m in parent_files):
            raise ValueError(f"Comparison or fit source changed since the parents: {p}")
    records = {p: json.loads(raw) for p, raw in sources.items()}
    raw_rows = Counter(
        (temp, obs, records[path]["reference"])
        for path in CP for temp, obs in zip(*ordinates(records[path], "CPM"), strict=True)
    )
    if raw_rows != Counter(candidate_rows(acoustic)):
        raise ValueError("Validated FCC Al records do not match the parents' actual direct-fit rows")

    out.mkdir()
    marker = out / ".incomplete"
    marker.touch()
    for p, raw in sources.items():
        saved = out / "inputs" / p
        saved.parent.mkdir(parents=True, exist_ok=True)
        saved.write_bytes(raw)
    for name in (Path(__file__).name, "fcc_dilation.py", "fcc_volume.py", "bigdeli_baseline.py", "fcc-model-selection.md"):
        (out / name).write_bytes(Path(__file__).with_name(name).read_bytes())
    joint_summary = (args.joint_parent / "summary.json").read_bytes()
    acoustic_manifest, joint_manifest = parent_files
    helper_hash = digest((out / "bigdeli_baseline.py").read_bytes())
    if (digest(joint_summary) != joint_manifest["summary.json"]
            or helper_hash != acoustic_manifest["bigdeli_baseline.py"]
            or helper_hash != json.loads(joint_summary)["helper_sha256"]["bigdeli_baseline.py"]):
        raise ValueError("Bigdeli evaluator has changed from the verified parent")

    inputs = DilationInputs(out / "inputs")
    snapshot = fit_candidate(records, acoustic, inputs, hashes, out)
    rows = candidate_rows(snapshot)
    if rows != candidate_rows(acoustic) or snapshot["provenance"]["gas_constant_J_per_mol_K"] != R:
        raise ValueError("The direct-fit rows or gas constant changed relative to the parent")
    t, observed, _ = map(np.asarray, zip(*rows, strict=True))
    terms = snapshot["coefficients"]["symbolic"]
    cp, enthalpy, dilated_cp = model_curves(snapshot, prior_models(acoustic, expanded), inputs, out)
    cv, _ = acoustic_and_einstein(t, terms, R)
    predicted = cp[FIT](t)
    np.testing.assert_allclose(predicted, snapshot["predictions"], rtol=3e-11, atol=1e-11)
    for label, prior in parents.items():
        np.testing.assert_allclose(cp[label](t), prior["predictions"], rtol=1e-10, atol=1e-11)
    norms = {name: float(np.linalg.norm((cp[name](t)-observed)/observed)) for name in (FIT, FIXED, *parents)}
    np.testing.assert_allclose(norms[FIT], snapshot["objective"]["value"], rtol=1e-11)

    cp_stats = cp_review(out, rows, cp)
    h_stats = enthalpy_review(out, records, enthalpy, cp, inputs)
    range_metrics = cp_stats["temperature"]
    interpretation = (
        f"Replacing qT⁴ and refitting changes the fractional Cp norm from {norms[ACOUSTIC]:.6f} "
        f"to {norms[FIT]:.6f}. Relative to the acoustic parent, Cp RMSE below 100 K splits into "
        f"{range_metrics['Below 60 K'][ACOUSTIC]['rmse']:.3f} → {range_metrics['Below 60 K'][FIT]['rmse']:.3f} "
        f"below 60 K and {range_metrics['60–100 K'][ACOUSTIC]['rmse']:.3f} → "
        f"{range_metrics['60–100 K'][FIT]['rmse']:.3f} at 60–100 K. At ≥600 K the RMSE is "
        f"{range_metrics['600 K and above'][FIT]['rmse']:.3f} J/(mol Al·K) compared with "
        f"{range_metrics['600 K and above'][ACOUSTIC]['rmse']:.3f} for the acoustic parent and "
        f"{range_metrics['600 K and above'][EXPANDED]['rmse']:.3f} for the expanded Einstein parent. "
        f"The signed Schmidt endpoint error is {range_metrics['Schmidt solid at 933.25 K'][FIT]['bias']:+.3f} "
        "J/(mol Al·K). These are in-sample comparisons. "
        "The independent Ditmars and McDonald enthalpy RMSEs are "
        f"{h_stats['Ditmars']['metrics'][FIT]['rmse']:.3f} and "
        f"{h_stats['McDonald']['metrics'][FIT]['rmse']:.3f} kJ/mol Al for the refit, compared with "
        f"{h_stats['Ditmars']['metrics'][FIXED]['rmse']:.3f} and "
        f"{h_stats['McDonald']['metrics'][FIXED]['rmse']:.3f} for the all-fixed dilation curve. "
        "No Gibbs calibration, XML export, or installation was performed."
    )
    summary = {
        "status": "unapproved", "fit": {
            "coefficients": terms,
            "fixed_acoustic_comparison": {name: acoustic["coefficients"]["symbolic"][name] for name in terms},
            "fixed_parents": {name: prior["coefficients"] for name, prior in parents.items()},
            "optimizer": snapshot["optimizer"], "objective_norms": norms,
            "parameter_scaling": snapshot["provenance"]["parameter_scaling"],
            "maximum_independent_Cp_error_J_mol_K": float(np.max(np.abs(predicted-snapshot["predictions"]))),
            "sensitivity": check_dilation(out, t, cv, predicted, inputs, terms, dilated_cp),
            "parents": parent_hashes, "source_sha256": hashes,
        },
        "cp": cp_stats, "enthalpy": h_stats, "bigdeli": benchmark_details(out, records, t),
        "versions": {name: version(name) for name in ("libreCalphad", "numpy", "scipy", "symengine", "sympy")},
        "interpretation": interpretation,
    }
    write_json(out / "summary.json", summary)
    report(out, summary)
    for p, raw in sources.items():
        if (args.datasets / p).read_bytes() != raw or (out / "inputs" / p).read_bytes() != raw:
            raise ValueError(f"Source bytes changed while fitting: {p}")
    write_json(out / "manifest.json", {"status": "unapproved", "files": {
        p.relative_to(out).as_posix(): digest(p.read_bytes())
        for p in sorted(out.rglob("*")) if p.is_file() and p != marker
    }})
    marker.unlink()
    verify_manifest(out)
    print(f"FCC Al dilation converged: Q={norms[FIT]:.8f}; {terms}")


if __name__ == "__main__":
    main()
