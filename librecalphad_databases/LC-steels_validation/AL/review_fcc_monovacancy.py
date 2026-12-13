"""Evaluate fixed equilibrium monovacancies on a detached FCC Al dilation parent."""

import argparse
from base64 import b64encode
from collections import Counter
from dataclasses import asdict, dataclass
from html import escape
import json
from pathlib import Path

import numpy as np

from fcc_dilation import AL, HIGH, INPUTS, LOW as LOW_T, DilationInputs, acoustic_and_einstein, dilation_increment
from fit_fcc_dilation import (
    BIGDELI, BIGDELI_EQUATIONS, CP, CP_PANELS, CV_DILATION_EQUATIONS, DH, FIT, INPUT_EQUATION, R,
    benchmark_details, bigdeli_curves, candidate_rows, cp_review, digest, enthalpy_review,
    integrated_dilation, ordinates, verify_manifest, write_csv, write_json,
)


FORMATION = AL / "evaluated/AL-MONOVACANCY_ARRHENIUS_H-FCC_A1-Khellaf2002.json"
VOLUME = AL / "evaluated/AL-MONOVACANCY_FORMATION_VOLUME_RATIO-FCC_A1-Khellaf2002-ref-55.json"
CANDIDATE = "fcc-dilation/candidate.json"
ADDED = "Monovacancies, bulk dilation retained"
OVERLAP = "Monovacancies, expansion overlap removed"
STYLES = {FIT: "C1-", ADDED: "C0-", OVERLAP: "C4-.", "Bigdeli Table 2": "C2--", "Bigdeli Table 1": "C3-."}


@dataclass(frozen=True)
class Monovacancies:
    h_f_J_mol: float
    s_f_over_R: float
    formation_volume_ratio: float

    def increments(self, temperature):
        """Return the dilute fraction, its derivative, and excess H and Cp."""
        t = np.asarray(temperature, dtype=float)
        if not np.all((LOW_T <= t) & (t <= HIGH)):
            raise ValueError(f"FCC Al monovacancy review requires {LOW_T} <= T <= {HIGH} K")
        h_f = self.h_f_J_mol
        x = np.exp(self.s_f_over_R - h_f/(R*t))
        dx = x*h_f/(R*t**2)
        return x, dx, h_f*x, h_f*dx

    def host_volume_and_expansion(self, t, volume, alpha):
        """Remove the modeled vacancy volume in the complete-overlap scenario."""
        x, dx, _, _ = self.increments(t)
        ratio = self.formation_volume_ratio
        factor = 1 + ratio*x
        return volume/factor, alpha - ratio*dx/factor


def load_monovacancies(records):
    h, v = (records[p] for p in (FORMATION, VOLUME))
    for record, output, units in (
        (h, "MONOVACANCY_ARRHENIUS_H", "J/mol of monovacancies"),
        (v, "MONOVACANCY_FORMATION_VOLUME_RATIO", "dimensionless"),
    ):
        if (
            record["disabled"] is not True or record["phases"] != ["FCC_A1"] or record["components"] != ["AL"]
            or record["bibtex"] != "KhellafSeegerEmrick2002AlVacancies" or record["output"] != output
            or record["conditions"] != {"T": -1, "P": -1} or record["source"]["units"] != units
            or np.shape(record["values"]) != (1, 1, 1)
        ):
            raise ValueError(f"Expected the archived Khellaf FCC Al input for {output}")
    enthalpy = h["values"][0][0][0]
    raw = h["source"]["raw"]
    entropy = raw["Sf_over_kB"]
    volume_ratio = v["values"][0][0][0]
    if (
        not np.all(np.isfinite([enthalpy, entropy, volume_ratio])) or enthalpy <= 0 or not (0 < volume_ratio <= 1)
        or not np.isclose(enthalpy, raw["Hf_eV_per_monovacancy"]*h["source"]["ev_per_defect_to_j_per_mol"],
                          rtol=1e-15, atol=0)
        or volume_ratio != v["source"]["raw"]["Vf_over_Vatomic"]
        or entropy - enthalpy/(R*HIGH) >= np.log(0.01)
    ):
        raise ValueError("The archived FCC Al parameters do not describe a consistent dilute monovacancy input")
    return Monovacancies(enthalpy, entropy, volume_ratio)


def review_curves(inputs, terms, vacancies, source_root):
    def host_scale(t):
        volume, alpha, modulus, _ = inputs.evaluate(t)
        host_volume, host_alpha = vacancies.host_volume_and_expansion(t, volume, alpha)
        return t*host_volume*modulus*host_alpha**2

    def parent_cp(t):
        cv, _ = acoustic_and_einstein(t, terms, R)
        return cv + dilation_increment(cv, inputs.evaluate(t)[-1])

    def overlap_cp(t):
        cv, _ = acoustic_and_einstein(t, terms, R)
        return cv + dilation_increment(cv, host_scale(t)) + vacancies.increments(t)[-1]

    def vacancy_increment(t, ref):
        return vacancies.increments(t)[2] - vacancies.increments(ref)[2]

    cp = {
        FIT: parent_cp,
        ADDED: lambda t: parent_cp(t) + vacancies.increments(t)[-1],
        OVERLAP: overlap_cp,
    }
    h = {
        FIT: lambda t, ref: integrated_dilation(inputs, terms, t, ref),
        ADDED: lambda t, ref: integrated_dilation(inputs, terms, t, ref) + vacancy_increment(t, ref),
        OVERLAP: lambda t, ref: (integrated_dilation(inputs, terms, t, ref, scale_at=host_scale)
                                 + vacancy_increment(t, ref)),
    }
    bigdeli_cp, bigdeli_h = bigdeli_curves(source_root)
    return {**cp, **bigdeli_cp}, {**h, **bigdeli_h}


def report(out, summary):
    def table(heading, headers, rows):
        head = "".join(f"<th>{escape(cell)}</th>" for cell in headers)
        body = ["<tr>" + "".join(f"<td>{escape(str(cell))}</td>" for cell in row) + "</tr>" for row in rows]
        return f"<h2>{escape(heading)}</h2><table><tr>{head}</tr>{''.join(body)}</table>"

    def paragraph(text):
        return f"<p>{escape(text)}</p>"

    labels = list(STYLES)
    parts = [
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>FCC Al monovacancies</title>',
        '<style>body{max-width:1320px;margin:2em auto;font:16px system-ui}img{width:100%}'
        'th,td{padding:.4em;border:1px solid #aaa}pre{white-space:pre-wrap}</style>',
        "<h1>FCC aluminum: equilibrium monovacancy sensitivity</h1>",
        paragraph(summary["result"]),
        paragraph("All coefficients are fixed; no optimization, fit objective, or weights were used. "
                  "The dilation parent is unchanged. The 337 reported solid Cp rows and the two original "
                  "FCC enthalpy references are evaluated on the near-ambient path indexed at 101325 Pa, "
                  "from 7.152 to 933.25 K. No pressure correction or subtraction from observations."),
        "<h2>Equations and fixed inputs</h2>",
        paragraph(CV_DILATION_EQUATIONS),
        paragraph(INPUT_EQUATION),
        paragraph("Monovacancies: x = exp(s_f/R − h_f/(RT)), x′ = x h_f/(R T²), "
                  "ΔG_v = −RTx, ΔH_v = h_fx, and ΔCp_v = h_fx′. x is a dimensionless dilute site fraction; "
                  "h_f is in J/mol vacancies and s_f in J/(mol vacancies·K). The increments are per mole of Al "
                  "in the dilute limit with no interactions. h_f and s_f/R come from Eq. (7) and §4.1 of "
                  "Khellaf et al. (2002); their Eq. (4) and monovacancy limit of Eq. (B·14) give the model. "
                  "The fixed coefficients are listed in the evidence below."),
        paragraph("Bulk-dilation add-on: Cp = parent Cp + ΔCp_v. Expansion-overlap sensitivity: "
                  "V_host = V_m/(1+ηx) and α_host = α_V − ηx′/(1+ηx), with η=V_f/V_A from Khellaf §4.6 "
                  "(quoting Emrick–McArdle). In the parent equation replace D_S by T V_host B_S α_host² "
                  "and then add ΔCp_v. Hold the same B_S, Cv and dilation joins in both cases. "
                  "Enthalpies use ΔH = H_Cv(T) − H_Cv(T_ref) + ∫[T_ref to T](Cp_shape−Cv)du, "
                  "where Cp_shape is the non-vacancy curve with the corresponding dilation and "
                  "H_Cv = 3R[w(s_A−θA)²/s_A + (1−w)θE/(exp(θE/T)−1)] + γT²/2, "
                  "s_A = sqrt(T²+θA²). Both monovacancy cases also add h_f[x(T)−x(T_ref)]. "
                  "ΔH and H_Cv are in J/mol Al before plotting and scoring in kJ/mol Al. "
                  "The total increments are checked by integrating the full Cp directly. No enthalpy offsets."),
        paragraph("Lu (2005), p. 73 and Fig. 3(c), combines bulk and lattice expansion and does not "
                  "resolve their small difference. Its curve can already contain some vacancy expansion. "
                  "The two assumed treatments of the overlap do not define an uncertainty interval. "
                  "The fixed parent Cv also came from bulk calorimetry. Extending the constant formation "
                  "parameters to melting and extending η beyond the reference quench are approximations. "
                  "Divacancies, temperature-dependent formation thermodynamics and changes in B_S are unmodeled."),
        paragraph(BIGDELI_EQUATIONS + " Bigdeli ΔH is H(T)−H(T_ref); neither holdout crosses a branch jump. "
                  "The Ditmars reference at 273.15 K uses the analytic extension."),
        table("Cp RMSE (J/mol Al/K)", ["Temperature range", "Rows", *labels], (
            (group, values[FIT]["n"], *(f"{values[label]['rmse']:.4f}" for label in labels))
            for group, values in summary["cp"]["temperature"].items()
        )),
        table("Enthalpy RMSE (kJ/mol Al)", ["Source", "FCC zero (K)", *labels], (
            (source, entry["reference_K"], *(f"{entry['metrics'][label]['rmse']:.4f}" for label in labels))
            for source, entry in summary["enthalpy"].items()
        )),
    ]
    for file in ("cp-comparison.png", "enthalpy-comparison.png"):
        image = b64encode((out / file).read_bytes()).decode("ascii")
        parts.append(f'<img alt="{file}" src="data:image/png;base64,{image}">')
    parts.append("<details><summary>Coefficients, source hashes, metrics and branch evidence</summary>"
                 f"<pre>{escape(json.dumps(summary, indent=2))}</pre></details></html>")
    (out / "report.html").write_text("\n".join(parts) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("dilation-parent", "datasets", "output-dir"):
        parser.add_argument(f"--{argument}", required=True, type=Path)
    args = parser.parse_args()
    parent = args.dilation_parent
    out = args.output_dir
    raw_manifest, manifest = verify_manifest(parent)
    parent_inputs = [Path("inputs") / p for p in (*CP, *(entry[0] for entry in DH.values()), *BIGDELI.values(), *INPUTS)]
    content = {p: (parent / p).read_bytes() for p in (*parent_inputs, Path(CANDIDATE))}
    for name in ("fcc_dilation.py", "fcc_volume.py", "bigdeli_baseline.py"):
        content[Path(name)] = Path(__file__).with_name(name).read_bytes()
    if any(digest(raw) != manifest[p.as_posix()] for p, raw in content.items()):
        raise ValueError("Parent inputs or baseline evaluators do not match the verified dilation run")
    snapshot = json.loads(content[Path(CANDIDATE)])
    terms = snapshot["coefficients"]["symbolic"]
    basis = snapshot["provenance"]["normalization_basis"]
    if (
        snapshot["outcome"] != "converged" or not snapshot["numerically_valid"]
        or snapshot["provenance"]["gas_constant_J_per_mol_K"] != R
        or basis != "J/(mol Al K), per mole of Al atoms; original reported temperatures, no conversion"
        or set(terms) != {"theta_A", "theta_E", "w", "gamma_e"}
    ):
        raise ValueError("Expected a finite FCC Al dilation parent on the original Al atom basis")
    sources = {p.relative_to("inputs"): content[p] for p in parent_inputs}
    sources.update({p: (args.datasets / p).read_bytes() for p in (FORMATION, VOLUME)})
    records = {p: json.loads(raw) for p, raw in sources.items()}
    rows = candidate_rows(snapshot)
    source_rows = Counter((t, y, records[p]["reference"]) for p in CP
                          for t, y in zip(*ordinates(records[p], "CPM"), strict=True))
    if source_rows != Counter(rows):
        raise ValueError("The saved dilation objective and archived Cp observations differ")
    vacancies = load_monovacancies(records)

    out.mkdir()
    marker = out / ".incomplete"
    marker.touch()
    for path, raw in sources.items():
        destination = out / "inputs" / path
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(raw)
    (out / "parent-manifest.json").write_bytes(raw_manifest)
    (out / "parent-candidate.json").write_bytes(content[Path(CANDIDATE)])
    for name in ("fcc_dilation.py", "fcc_volume.py", "bigdeli_baseline.py",
                 "fit_fcc_dilation.py", Path(__file__).name, "fcc-model-selection.md"):
        path = Path(name)
        (out / path).write_bytes(content[path] if path in content else Path(__file__).with_name(name).read_bytes())

    inputs = DilationInputs(out / "inputs")
    cp, h = review_curves(inputs, terms, vacancies, out / "inputs")
    t, observed, _ = map(np.asarray, zip(*rows, strict=True))
    predictions = {label: cp[label](t) for label in (FIT, ADDED, OVERLAP)}
    np.testing.assert_allclose(predictions[FIT], snapshot["predictions"], rtol=3e-11, atol=1e-11)
    cp_stats = cp_review(out, rows, cp, styles=STYLES, primary=OVERLAP,
                         panels=(*CP_PANELS, ("Near melting", 800, HIGH)))
    h_stats = enthalpy_review(out, records, h, cp, inputs, styles=STYLES, checked=(FIT, ADDED, OVERLAP))

    volume, alpha, _, _ = inputs.evaluate(t)
    host_v, host_alpha = vacancies.host_volume_and_expansion(t, volume, alpha)
    x, dx, enthalpy, vacancy_cp = vacancies.increments(t)
    overlap = predictions[ADDED]-predictions[OVERLAP]
    write_csv(out / "vacancy-contributions.csv", (
        "T_K", "monovacancy_fraction", "fraction_derivative_K_inv", "vacancy_G_J_mol", "vacancy_H_J_mol",
        "vacancy_Cp_J_mol_K", "bulk_Vm_m3_mol", "host_Vm_m3_mol", "bulk_alpha_K_inv", "host_alpha_K_inv",
        "removed_dilation_J_mol_K",
    ), zip(t, x, dx, -R*t*x, enthalpy, vacancy_cp, volume, host_v, alpha, host_alpha, overlap, strict=True))
    endpoint = np.flatnonzero(t == HIGH).item()
    residuals = {label: float(values[endpoint]-observed[endpoint]) for label, values in predictions.items()}
    result = (
        f"At {HIGH} K the fixed term adds {vacancy_cp[endpoint]:.3f} J/(mol Al·K). "
        f"The overlap scenario gives back {overlap[endpoint]:.3f} J/(mol Al·K) of that gain. "
        f"The signed Schmidt residual is {residuals[FIT]:+.3f} for the parent, {residuals[ADDED]:+.3f} "
        f"with the full addition and {residuals[OVERLAP]:+.3f} after allowing for the expansion overlap."
    )
    summary = {
        "outcome": "not_optimized", "scope": "detached sensitivity", "result": result,
        "normalization_basis": basis, "parent_coefficients": terms, "vacancy_coefficients": asdict(vacancies),
        "parent_manifest_sha256": digest(raw_manifest), "parent_candidate_sha256": digest(content[Path(CANDIDATE)]),
        "source_sha256": {p.as_posix(): digest(raw) for p, raw in sources.items()},
        "Cp_norm_diagnostic": {label: float(np.linalg.norm((y-observed)/observed)) for label, y in predictions.items()},
        "Schmidt_endpoint": {
            "T_K": HIGH, "monovacancy_fraction": float(x[endpoint]),
            "vacancy_Cp_J_mol_K": float(vacancy_cp[endpoint]), "removed_dilation_J_mol_K": float(overlap[endpoint]),
            "residual_J_mol_K": residuals,
        },
        "max_abs_change_below_100_K_J_mol_K": {
            label: float(np.max(np.abs((values-predictions[FIT])[t < 100])))
            for label, values in predictions.items() if label != FIT
        },
        "cp": cp_stats, "enthalpy": h_stats, "bigdeli": benchmark_details(out, records, t),
    }
    write_json(out / "summary.json", summary)
    report(out, summary)
    if ((parent / "manifest.json").read_bytes() != raw_manifest
            or (parent / CANDIDATE).read_bytes() != content[Path(CANDIDATE)]):
        raise ValueError("Dilation parent changed during the review")
    for path, raw in sources.items():
        original = args.datasets / path if path in (FORMATION, VOLUME) else parent / "inputs" / path
        if original.read_bytes() != raw or (out / "inputs" / path).read_bytes() != raw:
            raise ValueError(f"Source changed during review: {path}")
    write_json(out / "manifest.json", {"status": "detached sensitivity", "files": {
        p.relative_to(out).as_posix(): digest(p.read_bytes())
        for p in sorted(out.rglob("*")) if p.is_file() and p != marker
    }})
    marker.unlink()
    verify_manifest(out)
    print(result)


if __name__ == "__main__":
    main()
