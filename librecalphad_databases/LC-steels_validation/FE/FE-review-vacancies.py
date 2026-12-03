"""Build and review detached pure-Fe CEF vacancy models from explicit inputs."""

import argparse
import base64
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
import json
import math
from pathlib import Path
from shutil import copyfile
import sys

import numpy as np
from pycalphad import Database, Model, equilibrium, variables as v
from scipy.optimize import brentq
from symengine import And, Lambdify, Piecewise, S, Symbol
from tinydb import where

from librecalphad_databases.endmember_implementation import _copy_database


PHASE = "BCC_A2"
COMPONENTS = ["FE", "VA"]
CONDENSED = [PHASE, "FCC_A1", "LIQUID"]
FE, VA = (v.Y(PHASE, 0, species) for species in COMPONENTS)
INTERSTITIAL_VA = v.Y(PHASE, 1, "VA")
FULL = {FE: 1.0, VA: 0.0, INTERSTITIAL_VA: 1.0}
R = float(v.R)
P = 100_000.0
EMPTY = 250_000.0
ENTROPIES = (0.0, 1.5, 3.0)
REVIEW_BOUNDS = (300.0, 1900.0)
SEED_UPPER = 10_000.0
PROPERTIES = ("G_J_mol", "H_J_mol", "S_J_mol_K", "Cp_J_mol_K")
COLUMNS = ("T_K", "y_VA_Fe_site", "dilute_y_VA", "Hf_J_mol_VA", "Sf_J_mol_VA_K",
           *(f"{prefix}_{prop}" for prefix in ("seed", "relaxed", "delta") for prop in PROPERTIES),
           "FCC_G_J_mol", "liquid_G_J_mol")

EQUATIONS = """Sublattices: (Fe,Va)₁:(Va)₃; x = y(Va) on the Fe sublattice.
g₀(T) = gref(T) + gEinstein(T) + gXiong(T), the supplied fully
occupied BCC Model Gibbs energy, with its original reference and branches.
gsite(T,x) = (1−x)g₀(T) + xA + x(1−x)L(T) + RT f(x)
f(x) = (1−x) ln(1−x) + x ln(x); f(0) = f(1) = 0.
g(T,x) = gsite/(1−x) = g₀ + Ax/(1−x) + xL + RT f(x)/(1−x).
L(T) = gf(T) − A; A = 250000 J/mol sites (empty-lattice barrier).
gf(T) = HPM − sRT + ΔH b(T); ΔH = HFM − HPM.
b(T) = (1−T/Tc)³ for T < Tc; b(T) = 0 otherwise.
Hf = gf − T gf′ = HPM + ΔH(1−T/Tc)²(1+2T/Tc) below Tc,
                  HPM otherwise.
Sf = −gf′ = sR + 3 ΔH/Tc (1−T/Tc)² below Tc, sR otherwise.
g, H = g − T gT, S = −gT and Cp = −T gTT at fixed occupancy
are per mole Fe atoms. For relaxed BCC solve N(T,x) = 0:
N = A + (1−x)² L + RT ln(x); gx = N/(1−x)².
The relaxed H and S use fixed-x derivatives at x = xeq (envelope
theorem). The relaxed Cp = −T x L″ + T gTx²/gxx + Cp₀, where
gTx = L′ + R ln(x)/(1−x)² and gxx = (RT/x − 2(1−x)L)/(1−x)² at xeq.
As x → 0, g = g₀ and xeq ≈ exp(−gf/RT) in the dilute limit.
As x → 1, gsite → A and g → +∞; the empty lattice has no Fe atoms.
Since L < 0, Nx > 0 on (0,1), so there is exactly one minimum.
The FCC and liquid comparisons use the unchanged seed Model GM.
Unary phase transitions solve equality of the competing atom-molar
Gibbs energies; stable phases minimize G among BCC, FCC and liquid."""


def read_enthalpies(path):
    source = json.loads(path.read_text())
    if (source.get("output") != "VACANCY_FORMATION_H" or
            source.get("bibtex") != "DeSchepper1983Vacancies" or
            source.get("disabled") is not True):
        raise ValueError("Expected the validated De Schepper vacancy enthalpy record")
    rows = source["source"]["rows"]
    values = [value for [value] in source["values"][0]]
    if ([row["label"] for row in rows] != [
        "preferred-paramagnetic", "fully-ordered-limit", "alternative-paramagnetic"
    ] or len(values) != 3 or not 0 < values[0] < values[1] < EMPTY):
        raise ValueError("Unexpected De Schepper row labels or enthalpy scale")
    return rows, values[:2]


def vacancy_interaction(tc, h_pm, h_fm, entropy):
    pm = h_pm - EMPTY - entropy * R * v.T
    return Piecewise(
        (pm + (h_fm - h_pm) * (1 - v.T / tc)**3, v.T < tc),
        (pm, True),
    )


def branch(expression, temperature):
    """Select the seed's single-level T branches without interpolating them."""
    replacements = {}
    for piece in expression.atoms(Piecewise):
        terms, conditions = piece.args[::2], piece.args[1::2]
        replacements[piece] = next(term for term, condition in zip(terms, conditions)
                                   if condition.subs({v.T: temperature}) == S.true)
    selected = expression.xreplace(replacements)
    if not selected.free_symbols <= {v.T} or selected.atoms(Piecewise):
        raise ValueError("Unexpected symbolic structure in the occupied BCC seed")
    return selected


def intervals(low, high, cut):
    return Piecewise(
        (low, And(0 <= v.T, v.T < cut)),
        (high, And(cut <= v.T, v.T < SEED_UPPER)),
        (0, True),
    )


def build_trial(seed, occupied, h_pm, h_fm, entropy):
    phase = seed.phases[PHASE]
    if (tuple(phase.sublattices) != (1, 3) or
            tuple({str(species) for species in site} for site in phase.constituents)
            != ({"FE"}, {"VA"})):
        raise ValueError("The seed BCC phase must be the unary (Fe)₁:(Va)₃ model")
    query = where("phase_name") == PHASE
    records = {record["parameter_type"]: record for record in seed.search(query)}
    if (len(seed.search(query)) != 4 or set(records) != {"G", "THETA", "BMAGN", "TC"}
            or any(record["parameter_order"] != 0 for record in records.values())):
        raise ValueError("Expected only the LC-steels unary BCC G, THETA, BMAGN and TC")
    if {"FEVREF", "FEVINT"} & seed.symbols.keys():
        raise ValueError("The seed already defines a vacancy trial symbol")

    tc = float(occupied.TC.xreplace(FULL))
    native = (occupied.models["mag"] + occupied.models["ein"]).xreplace(FULL)
    # XML intervals include their lower bound; the installed Xiong model
    # instead uses its low branch at Tc. Retain it at the exact binary64 Tc.
    magnetic_cut = math.nextafter(tc, math.inf)
    trial = _copy_database(seed)
    trial.add_phase_constituents(PHASE, [COMPONENTS, ["VA"]])
    trial.phases[PHASE].model_hints.clear()
    trial._parameters.remove(query)
    trial.symbols["FEVREF"] = intervals(branch(native, tc / 2),
                                        branch(native, 1.5 * tc), magnetic_cut)
    interaction = vacancy_interaction(tc, h_pm, h_fm, entropy)
    trial.symbols["FEVINT"] = intervals(*interaction.args[::2], tc)
    configs = ((("FE",), ("VA",)), (("VA",), ("VA",)), (("FE", "VA"), ("VA",)))
    for config, expression in zip(configs, (
        records["G"]["parameter"] + Symbol("FEVREF"), S(EMPTY), Symbol("FEVINT"),
    ), strict=True):
        trial.add_parameter("G", PHASE, config, 0, expression)
    return trial, tc, interaction


def compile_thermo(expression, variables):
    entropy = -expression.diff(v.T)
    return Lambdify(variables, [expression, expression + v.T * entropy,
                                entropy, v.T * entropy.diff(v.T)], backend="llvm")


def model_thermo(database, phase):
    model = Model(database, COMPONENTS, phase)
    if phase == PHASE and VA in model.GM.free_symbols:
        return compile_thermo(model.GM.xreplace({INTERSTITIAL_VA: 1}), [v.T, FE, VA])
    occupancy = dict.fromkeys(model.site_fractions, 1.0)
    return compile_thermo(model.GM.xreplace(occupancy), [v.T])


def correction(temperature, interaction):
    """Return the unique Fe-site vacancy fraction and relaxed ΔG/ΔH/ΔS/ΔCp."""
    t = temperature
    l, slope, curvature = interaction(t)
    if l >= 0:
        raise ValueError("The empty-lattice barrier must exceed formation Gibbs energy")
    # Solve in log(x), so the dilute branch is resolved even at small x.
    rt = R * t
    logx = brentq(lambda u: EMPTY + l * (1 - math.exp(u))**2 + rt * u,
                  -1 - EMPTY / rt, 0.0)
    x = math.exp(logx)
    y = 1 - x
    mix = math.log1p(-x) + x * logx / y
    enthalpy = EMPTY * x / y + x * (l - t * slope)
    entropy = -x * slope - R * mix
    gtx = slope + R * logx / y**2
    gxx = (rt / x - 2 * y * l) / y**2
    cp = -t * x * curvature + t * gtx**2 / gxx
    return x, np.array([enthalpy - t * entropy, enthalpy, entropy, cp])


def properties(temperature, x, interaction):
    """Independent fixed-occupancy correction per mole Fe atoms."""
    l, slope, curvature = interaction(temperature)
    y = 1 - x
    mix = math.log1p(-x) + x * math.log(x) / y
    enthalpy = EMPTY * x / y + x * (l - temperature * slope)
    entropy = -x * slope - R * mix
    return np.array([enthalpy - temperature * entropy, enthalpy, entropy,
                     -temperature * x * curvature])


def phase_crossings(bcc_g, fcc_g, liquid_g):
    return [
        brentq(lambda t: bcc_g(t) - fcc_g(t), 1100, 1250),
        brentq(lambda t: bcc_g(t) - fcc_g(t), 1550, 1750),
        brentq(lambda t: bcc_g(t) - liquid_g(t), 1780, 1840),
    ]


def review_case(seed, occupied, values, entropy, output):
    trial, tc, expression = build_trial(seed, occupied, *values, entropy)
    xml = output / f"fe-vacancies-s{entropy:g}.xml"
    trial.to_file(str(xml), fmt="xml", if_exists="raise")
    reloaded = Database(str(xml))
    for name in set(seed.phases) - {PHASE}:
        assert seed.phases[name] == reloaded.phases[name]
        query = where("phase_name") == name
        assert seed.search(query) == reloaded.search(query)
    assert seed.refstates == reloaded.refstates
    assert all(reloaded.symbols[name] == value for name, value in seed.symbols.items())

    baseline, native, loaded = (model_thermo(db, PHASE) for db in (seed, trial, reloaded))
    fcc, liquid = [model_thermo(reloaded, phase) for phase in CONDENSED[1:]]
    fcc_seed, liquid_seed = [model_thermo(seed, phase) for phase in CONDENSED[1:]]
    interaction = Lambdify([v.T], [expression, expression.diff(v.T),
                                  expression.diff(v.T, 2)], backend="llvm")
    temperatures = sorted(set(np.linspace(*REVIEW_BOUNDS, 321)) | {
        math.nextafter(tc, -math.inf), tc, math.nextafter(tc, math.inf),
        math.nextafter(1811.0, -math.inf), 1811.0, math.nextafter(1811.0, math.inf),
        1043.0, 1183.0, 1750.0, 1800.0,
    })
    errors = {name: np.zeros(4) for name in ("occupied", "roundtrip", "fixed_occupancy")}
    table = []
    for t in temperatures:
        t = float(t)
        np.testing.assert_array_equal(fcc(t), fcc_seed(t))
        np.testing.assert_array_equal(liquid(t), liquid_seed(t))
        x, delta = correction(t, interaction)
        # Below the solver's dilute resolution, check the analytic limiting
        # prediction separately instead of treating its floor as an observation.
        dilute = math.exp(-(interaction(t)[0] + EMPTY) / (R * t))
        assert 0 < x <= dilute * (1 + 1e-11) and x < 1e-3
        original = baseline(t)
        errors["occupied"] = np.maximum(errors["occupied"],
                                        abs(loaded([t, 1, 0]) - original))
        for vacancy in (max(x, 1e-12), 0.5, 0.99, 0.9999):
            state = [t, 1 - vacancy, vacancy]
            checked = loaded(state)
            errors["roundtrip"] = np.maximum(errors["roundtrip"], abs(checked - native(state)))
            expected = original + properties(t, vacancy, interaction)
            errors["fixed_occupancy"] = np.maximum(errors["fixed_occupancy"], abs(checked - expected))
        near_empty = loaded([t, 0.0001, 0.9999])[0]
        assert near_empty - original[0] > 1e9
        assert abs(near_empty * 0.0001 / EMPTY - 1) < 0.001
        if x >= 1e-12:
            np.testing.assert_allclose(loaded([t, 1 - x, x])[:3], (original + delta)[:3],
                                       atol=1e-7, rtol=1e-12)
        l, slope, _ = interaction(t)
        table.append([t, x, dilute, (l + EMPTY) - t * slope, -slope,
                      *original, *(original + delta), *delta, fcc(t)[0], liquid(t)[0]])
    for maximum in errors.values():
        np.testing.assert_array_less(maximum, [2e-5, 2e-5, 1e-8, 1e-8])

    baseline_crossings = phase_crossings(lambda t: baseline(t)[0],
                                         lambda t: fcc(t)[0], lambda t: liquid(t)[0])

    def relaxed_g(t):
        return baseline(t)[0] + correction(t, interaction)[1][0]

    crossings = phase_crossings(relaxed_g, lambda t: fcc(t)[0], lambda t: liquid(t)[0])
    stable_order = np.array([0, 1, 0, 2])
    for prefix, roots in (("seed", baseline_crossings), ("relaxed", crossings)):
        columns = [COLUMNS.index(name) for name in (
            f"{prefix}_G_J_mol", "FCC_G_J_mol", "liquid_G_J_mol")]
        away_from_ties = np.all(abs(np.subtract.outer(temperatures, roots)) > 1e-7, axis=1)
        winners = np.argmin(np.array(table)[:, columns], axis=1)
        expected = stable_order[np.searchsorted(roots, temperatures)]
        np.testing.assert_array_equal(winners[away_from_ties], expected[away_from_ties])
    for t, name in zip([900, 1300, 1750, 1850], [PHASE, "FCC_A1", PHASE, "LIQUID"]):
        result = equilibrium(reloaded, COMPONENTS, CONDENSED, {v.N: 1, v.P: P, v.T: t})
        assert set(result.Phase.values.flat) - {""} == {name}

    solver_checks = []
    ordered = Model(reloaded, COMPONENTS, PHASE).site_fractions
    for t in (1500, 1750, 1800, 1900):
        result = equilibrium(reloaded, COMPONENTS, [PHASE], {v.N: 1, v.P: P, v.T: t})
        actual = float(result.Y.values.reshape(-1, len(ordered))[0, ordered.index(VA)])
        expected, delta = correction(t, interaction)
        g_reloaded = float(result.GM.item())
        np.testing.assert_allclose(actual, expected, rtol=0.01, atol=1e-8)
        # The coupled equilibrium solver reports GM at finite tolerance.
        error_g = g_reloaded - (baseline(t)[0] + delta[0])
        np.testing.assert_allclose(error_g, 0, atol=1e-5)
        solver_checks.append([t, actual, expected, g_reloaded, error_g])

    with (output / f"s{entropy:g}.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(COLUMNS)
        writer.writerows(table)
    return np.array(table), {
        "s_PM_over_R": entropy, "Tc_K": tc, "max_abs_errors_G_H_S_Cp": {
            key: list(value) for key, value in errors.items()
        }, "seed_crossings_K": baseline_crossings, "relaxed_crossings_K": crossings,
        "engine_checks_T_actual_y_expected_y_G_G_error": solver_checks,
        "temperature_rows": len(table),
        "native_expressions": {
            name: str(trial.symbols[name]) for name in ("FEVREF", "FEVINT")
        },
    }


def plot_review(cases, output):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    for rows, review in cases:
        label = f"Sf(PM)/R = {review['s_PM_over_R']:g}"
        t = rows[:, 0]
        axes[0, 0].semilogy(t, 1e6 * rows[:, 1], label=label)
        for axis, name in ((axes[0, 1], "delta_G_J_mol"), (axes[1, 0], "delta_Cp_J_mol_K")):
            # These are smooth vacancy corrections; the seed branch switch cancels.
            axis.plot(t, rows[:, COLUMNS.index(name)], label=label)
    phase_diagram = [(f"Sf(PM)/R = {review['s_PM_over_R']:g}", review["relaxed_crossings_K"])
                     for _, review in cases]
    phase_diagram.append(("LC-steels seed", cases[0][1]["seed_crossings_K"]))
    for label, crossings in phase_diagram:
        boundaries = [REVIEW_BOUNDS[0], *crossings, REVIEW_BOUNDS[1]]
        for i, (lo, hi) in enumerate(zip(boundaries, boundaries[1:])):
            phase = ("BCC α", "FCC γ", "BCC δ", "Liquid")[i]
            color = ("#3172a6", "#32925c", "#3172a6", "#e08232")[i]
            axes[1, 1].plot([lo, hi], [label, label], lw=6, color=color, solid_capstyle="butt")
            if label == "LC-steels seed":
                axes[1, 1].annotate(phase, ((lo + hi) / 2, label),
                                    xytext=(0, 18 if i == 3 else 8),
                                    textcoords="offset points", ha="center", fontsize=8)
    for axis, ylabel in zip(axes.flat, ("Fe-site vacancies (ppm)", "ΔG (J/mol Fe)",
                                         "ΔCp (J/mol Fe/K)", "Stable condensed phase")):
        axis.set(xlabel="Temperature (K)", ylabel=ylabel)
    for axis in (axes[0, 0], axes[0, 1], axes[1, 0]):
        axis.legend(fontsize=8)
    axes[1, 1].margins(y=0.35)
    fig.savefig(output / "unary-review.png", dpi=135)
    plt.close(fig)


def write_report(cases, rows, values, seed, output):
    enthalpy_rows = "".join(
        f"<tr><td>{escape(row['label'])}</td><td>{row['value_eV']:.2f} ± "
        f"{row['reported_plus_minus_eV']:.2f}</td><td>{'0 (fixed anchor)' if i < 2 else 'unused; correlated'}</td></tr>"
        for i, row in enumerate(rows)
    )
    review_rows = ""
    for table, review in cases:
        at_delta = table[table[:, 0] == 1750][0]
        shifts = np.subtract(review["relaxed_crossings_K"], review["seed_crossings_K"])
        delta_g = at_delta[COLUMNS.index("delta_G_J_mol")]
        delta_cp = at_delta[COLUMNS.index("delta_Cp_J_mol_K")]
        review_rows += (f"<tr><td>{review['s_PM_over_R']:g}</td>"
                        f"<td>{1e6 * at_delta[1]:.4f}</td><td>{delta_g:.5f}</td>"
                        f"<td>{delta_cp:.5f}</td>"
                        + "".join(f"<td>{shift:+.5f}</td>" for shift in shifts) + "</tr>")
    expressions = escape(str(seed.symbols["GBCCFE"]))
    for _, review in cases:
        expressions += "\n\n" + escape(
            f"Sf(PM)/R = {review['s_PM_over_R']:g}\n" +
            "\n".join(f"{name} = {expr}" for name, expr in review["native_expressions"].items())
        )
    image = base64.b64encode((output / "unary-review.png").read_bytes()).decode("ascii")
    baseline = ", ".join(f"{t:.5f}" for t in cases[0][1]["seed_crossings_K"])
    max_errors = "\n".join(
        f"Sf(PM)/R = {review['s_PM_over_R']:g}: " +
        "; ".join(f"{name}: " + ", ".join(f"{value:.3g}" for value in maxima)
                  for name, maxima in review["max_abs_errors_G_H_S_Cp"].items())
        for _, review in cases
    )
    (output / "report.html").write_text(f"""<!DOCTYPE html>
<html lang="en"><meta charset="utf-8"><title>Pure BCC iron: Fe-site vacancy trial</title>
<style>body{{font:16px/1.55 system-ui;max-width:70rem;margin:2rem auto;padding:0 1rem}}
table{{border-collapse:collapse}}td,th{{padding:.4rem;border:1px solid #bbb}}
img{{max-width:100%;height:auto}}pre{{white-space:pre-wrap;overflow-wrap:anywhere;background:#eef2f6;padding:1rem}}</style>
<h1>Pure BCC iron: Fe-site vacancy trial</h1>
<p>Detached LC-steels unary review at 1 bar, 300–1900 K. The fully occupied BCC limit
preserves G, H, S and Cp. Relaxation introduces a small additional Gibbs stabilization
and Cp term. This is an entropy sensitivity study; no optimization, objective or weights
were used. There are no independent vacancy fractions in the supplied paper.</p>
<h2>Fixed evidence and assumptions</h2>
<p><a href="https://doi.org/10.1103/PhysRevB.27.5257">De Schepper et al. (1983)</a>,
Table III and Appendix A. The PM anchor is inferred from nearly pure α-Fe
near 1043–1183 K; the fully ordered limit is inferred via C–vacancy trapping in a
50 at. ppm C specimen. Its signal is sensitive around 940–1043 K. The two limits
fix HPM = {values[0]:.6f} and HFM = {values[1]:.6f} J/mol vacancies. A zero residual
on a fixed anchor is by construction.</p>
<table><tr><th>Source reduction</th><th>eV/vacancy (reported ±)</th><th>Residual in eV</th></tr>{enthalpy_rows}</table>
<p>The PM formation entropy sR is set to 0, 1.5R or 3R (unfitted illustrative cases,
not an uncertainty interval). The trapping-rate prefactor does not identify s.
The cubic Gibbs interpolation reproduces the enthalpy limits while keeping gf and its
first two T derivatives continuous at the seed Tc = {cases[0][1]['Tc_K']:.8f} K.
It is a proxy for the loss of magnetic order, not the paper's measured-magnetization
interpolation. The inferred entropy below Tc is part of that proxy, not an independent
observation or a cryogenic prediction. Constant PM enthalpy and entropy continued into
δ and metastable BCC are extrapolations. A is a chosen positive CEF barrier; L defines
the dilute formation energy with that barrier and does not represent a fitted
vacancy-pair interaction. The effective native XML freezes the occupied Einstein and
Xiong energy in G(FE:VA), avoiding spurious composition dependence on the Fe
sublattice. It does not export a vacancy-dependent magnetic moment or Curie temperature.</p>
<h2>Equations</h2><pre>{escape(EQUATIONS)}</pre>
<p>R = {R:g} J/(mol·K) from pycalphad; T in K. A and L are in J/mol
substitutional sites; gf, Hf and Sf are per mole of isolated Fe-site defects.
The interstitial sublattice remains entirely vacant. The native XML is for this
unary review only; the wider seed parameter masks do not extend the reviewed range.</p>
<details><summary>Exact BCC reference and native vacancy functions</summary><pre>g₀ = GBCCFE + FEVREF
GBCCFE = {expressions}</pre></details>
<h2>Sensitivity and phase stability</h2>
<p>Seed crossings (α→γ, γ→δ, δ→liquid): {baseline} K. Shifts below are relative
to the same seed and magnetic engine. The band plot is a unary condensed phase diagram.</p>
<table><tr><th>Sf(PM)/R</th><th>Vacancies at 1750 K (Fe-site ppm)</th>
<th>ΔG at 1750 K (J/mol Fe)</th><th>ΔCp at 1750 K (J/mol Fe/K)</th>
<th>α→γ ΔT (K)</th><th>γ→δ ΔT (K)</th><th>δ→liquid ΔT (K)</th></tr>{review_rows}</table>
<img src="data:image/png;base64,{image}" alt="Vacancy fractions, Gibbs and heat-capacity changes, and stable unary phases">
<p>Maximum absolute differences in G, H, S, Cp (per mole Fe, J and K units):
occupied vs seed; native XML vs in-memory CEF; fixed occupancy vs the formula.</p>
<pre>{escape(max_errors)}</pre>
<p>Checked reloaded pycalphad equilibrium occupations at 1500, 1750, 1800 and
1900 K, the stable condensed phase at 900, 1300, 1750 and 1850 K, and the empty-lattice
divergence across the review grid. At very low x the reported equilibrium comes
from the analytic log-fraction solve. Relaxed Cp includes the occupancy response;
native Model Cp evaluated at a supplied occupancy holds that occupancy fixed.</p>
<h2>Priorities for review</h2>
<ol><li>Recover Schulte–Campbell–Jackman's high-T signal and Matter et al.'s
phase-resolved positron data. Determine whether δ trapping saturated and whether
an independent rate or vacancy fraction can constrain formation entropy.</li>
<li>Audit Li–Fu–Schneider and Sandberg for the temperature-dependent magnetic
contribution, and compare with independent high-temperature heat capacity before
subtracting any vacancy contribution already implicit in the seed.</li>
<li>Audit carbon–vacancy binding independently, then solve both sublattice
occupancies at fixed bulk C before assessing the Fe–C peritectic. These unary
crossings are not results for the binary peritectic.</li></ol>
<h2>Replay</h2>
<p>Use the source snapshots and software versions in manifest.json, with the
LibreCalphad databases package installed. From the bundle:</p>
<pre>python FE-review-vacancies.py --seed seed.xml --enthalpies vacancy-enthalpies.json --output ../vacancy-replay</pre>
</html>
""", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=Path, required=True)
    parser.add_argument("--enthalpies", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    output = args.output
    output.mkdir()
    marker = output / ".incomplete"
    marker.touch()
    for source, name in ((args.seed, "seed.xml"), (args.enthalpies, "vacancy-enthalpies.json"),
                         (Path(__file__), "FE-review-vacancies.py")):
        copyfile(source, output / name)
    seed = Database(str(output / "seed.xml"))
    occupied = Model(seed, COMPONENTS, PHASE)
    rows, values = read_enthalpies(output / "vacancy-enthalpies.json")
    cases = [review_case(seed, occupied, values, entropy, output) for entropy in ENTROPIES]
    plot_review(cases, output)
    write_report(cases, rows, values, seed, output)
    manifest = {
        "status": "not_optimized", "pressure_Pa": P, "review_bounds_K": REVIEW_BOUNDS,
        "evidence": "ESPEI-datasets/datasets/1-unary/Fe/evaluated/"
                    "FE-VACANCY_FORMATION_H-BCC_A2-DeSchepper1983-table-III.json",
        "software": {name: version(name) for name in
                     ("pycalphad", "pycalphad-xml", "numpy", "scipy", "symengine", "matplotlib")},
        "python": sys.version.split()[0],
        "sha256": {path.name: sha256(path.read_bytes()).hexdigest()
                   for path in sorted(output.iterdir()) if path != marker},
        "cases": [review for _, review in cases],
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    marker.unlink()


if __name__ == "__main__":
    main()
