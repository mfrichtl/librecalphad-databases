"""Plots and standalone report for the detached Fe vacancy assessment."""

from base64 import b64encode
from html import escape
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np


BCC, FCC, LIQ = PHASES = ("BCC_A2", "FCC_A1", "LIQUID")
PLOT_CASES = {
    "installed-seed": ("Installed seed, evaluated", "#747474", "--"),
    "vacancy-free": ("Vacancy-free refit", "#16598a", "-"),
    "fixed-b1.5-f1.5": ("Fixed-host, both s=1.5", "#a67b00", ":"),
    "joint-b1.5-f1.5": ("Joint refit, both s=1.5", "#ae4552", "-."),
    "bcc-fixed-vacancy-free": ("BCC shape fixed, vacancy-free", "#326d36", "--"),
    "bcc-fixed-joint-b1.5-f1.5": ("BCC shape fixed, both s=1.5", "#7a488b", "-"),
}
MELT_CASES = {
    "melt-vacancy-free": ("Imposed melt, vacancy-free", "#00776a", ":"),
    "melt-central": ("Imposed melt, central vacancies", "#00776a", "-"),
    "melt-bcc-fixed": ("Imposed melt, BCC shape fixed", "#7a488b", ":"),
    "melt-espei": ("Imposed melt, central ESPEI draw", "#00776a", "-."),
}
MARKERS = {
    "Braun–Kohlhaas (archival)": "s", "Cezairliyan–McClure": "o", "Rogez–Le Coze": "^",
    "Anderson–Hultgren (archival)": "D", "Orr–Chipman (evaluated)": "x",
}
CP_PANELS = (("alpha", BCC, 795., 1190.), ("gamma", FCC, 1175., 1675.),
             ("delta", BCC, 1685., 1811.))
MORRIS_SOURCE = "Morris et al. (1966)"
FERRIER_SOURCE = "Ferrier–Olette (1962)"
FERRIER_DROP = "Ferrier–Olette figure drop"
SCHAEFERS_SOURCE = "Schaefers et al. (1995)"
HTML_STYLE = """body{font:15px/1.55 system-ui;margin:2rem auto;max-width:1120px;padding:0 16px;color:#202431}
table{border-collapse:collapse;max-width:100%;margin:12px 0;font-size:13px}
th,td{border:1px solid #aab4bd;padding:5px 8px;text-align:left}
th{background:#e8eff5} pre{background:#f1f4f7;padding:12px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere}
img{width:100%;height:auto} details{margin:12px 0} code{overflow-wrap:anywhere}"""
EQUATIONS = """T is in K; P = 100000 Pa for predictions. Occupied and relaxed
G, H are J/mol Fe atoms; S, Cp are J/(mol Fe atoms K).
R is pycalphad's 8.3145 J/(mol K). G₀,phase is the effective occupied
LC-steels Model on the corrected Xiong engine (exact expressions below).
Gocc,BCC = G₀,BCC − kBCC(T−298.15)²/(2×1500).
Gocc,FCC = G₀,FCC − kFCC(T−298.15)²/(2×1500) + bG − bS(T−1400).
Gocc,liq = G₀,liq. k in J/(mol Fe K), bG in J/mol Fe, bS in J/(mol Fe K).
The affine-free shape adds ΔCp=k T/1500 and preserves H and S at 298.15 K.
H=G−T G_T; S=−G_T; Cp=−T G_TT. Tabulated H increases use
H_phase(T)−H_BCC(298.15 K); reaction properties are final minus initial at T.

For (Fe,Va)₁:(Va)₃ (BCC) or (Fe,Va)₁:(Va)₁ (FCC), x is the Fe-site
vacancy fraction, y=1−x. The atoms-per-formula denominator is y, not 1:
g_site = y Gocc + x A + xy L + RT[y ln(y)+x ln(x)].
g = g_site/y = Gocc + A x/y + x L + RT[ln(y)+x ln(x)/y].
A is in J per mole of sites, L = G_f−A, and A is initially 250000.
Separate sensitivity: A(T)=(2 J/(mol sites K))T, with G_f and host fixed.
G_f,BCC = H_PM − s_BCC RT + (H_FM−H_PM) [max(1−T/Tc,0)]³.
G_f,FCC = H_γ − s_FCC RT. H_PM, H_FM and H_γ are fixed, in J/mol vacancy;
s is nonconfigurational formation entropy at high T divided by R, independent
by phase. For the central case s=1.5, and the tested values are 0, 1.5, 3.
The cubic derivative supplies the BCC magnetic proxy and no FCC magnetic
law is inferred. Including −sRT here does not count configurational entropy twice.
For the full, dilute equilibrium solve N=A+y²L+RT ln(x)=0 in log(x).
g_x=N/y²; all local minimum roots are considered when A=2T.
g_Tx=(A′+R ln(x))/y²+L′ and g_xx=(RT/x−2yL)/y² at stationarity.
Use fixed-x H and S at the minimum; Cp_relaxed = Cp_occ−Tx G_f″+T g_Tx²/g_xx
(both empty-lattice choices have A″=0). G diverges at the empty endpoint
because A>0; as x→0 it tends to Gocc, with x_dilute=exp(−G_f/RT).
The native XML stores these same endmember and single interaction energies;
it embeds the occupied contribution on Fe, without vacancy-dependent magnetism.
Coexistence solves G_final(T*)−G_initial(T*)=0 after occupancy relaxation.
Stable unary phase is min(G_BCC,G_FCC,G_LIQUID), over 300–1900 K at 1 bar.

Joint objective Q = Σ_i [(prediction_i−observation_i)/σ_i]².
σ_i = base_scale × sqrt(n scored in the source/branch/property group) / JSON weight.
Scales: 1.2 J/(mol Fe K) for Cp, 80 J/mol for measured transition H,
3 J/mol for G equality at the two selected solid transition temperatures.
These are balancing scales, not errors determined from the observations.
For melt, enthalpy holdouts, excluded Curie peak and other comparators,
no weighted term is scored. The occupied Cp initialization uses the
candidate fitter's norm of row-wise relative errors, with the same occupied
equation differentiated twice; all its coefficients except k are fixed.
The fit and its replay exhibit exact input rows in the Cp prefit subbundles.
The fold's deterministic host optimization uses bounded linear-loss TRF.
The ESPEI ensemble uses ln L=Σ ln Normal(r_i;0,1) with the same residuals and
flat in-bound weight; scaled coordinates (k_BCC,k_FCC,b_G/100,b_S).
Bounds in scaled coordinates are ±(12,12,15,3). Fixed-host and empty-lattice
curves are evaluated without optimization. The BCC-shape-fixed refits set
kBCC=0 and release the same three FCC coefficients; no melting constraint
is introduced. The ensemble runs check the local likelihood and do not
establish posterior convergence or physical uncertainty."""
MORRIS_EQUATIONS = """

Morris Table 2 uses H_phase(T) − H_BCC(298 K) in J/mol Fe. Both terms
are phase-constrained and include relaxed vacancy enthalpy where present.
Retain the occupied host's 298.15 K anchor in G; it is distinct from
the printed experimental reference. The model has no pressure term,
so the nominal source pressure of 101325 Pa needs no model correction
from the 1 bar evaluation. Use a 500 J/mol Fe base scale for each branch
and the same sqrt(n)/JSON-weight rule as above (n=5 for δ, 14 for liquid).
These scales balance branches; the paper's regression scatter is not a
row-wise uncertainty. Both branches are included or held out together.
In the fixed-liquid arms, its only adjustable response in this
residual is the very small subtraction at 298 K when kBCC is free:
∂ΔH_liq/∂kBCC = (298.15² − 298²)/(2×1500) = 0.0298075 K.
For Table 3 at 1808 K, ΔH_fus = H_liq(1808) − H_BCC(1808); it is
derived from these same drops and contributes no separate objective term."""
FERRIER_EQUATIONS = """

Ferrier–Olette uses H_phase(T, P) − H_BCC(298.15 K, P) in J/mol Fe at the
reported apparatus pressure P=2666.45 Pa. The occupied G expressions and
all corrections are pressure-independent. Include relaxed vacancy enthalpy
where present. Use the same 500 J/mol Fe scale and sqrt(n)/JSON-weight rule
(n=7 for δ, 15 for liquid). A/B are methods within one acquisition, not
separate weight groups. The source's derived heats use H_final(T) − H_initial(T);
neither they nor the excluded 2210.15 K drop contribute to Q. The liquid
offset is tested through 2109.15 K in the fit; the stability scan is unchanged."""
MELT_EQUATIONS = """

For the imposed-melt arms only, G_liq = G₀,liq + ΔH_liq − T ΔS_liq.
At the Benz–Elliott adopted T_m = {temperature:g} K,
ΔS_liq = [G₀,liq(T_m) + ΔH_liq − G_δ,relaxed(T_m)] / T_m.
This uses the current BCC slope and relaxed δ vacancy contribution
(zero in the vacancy-free arm). The offset has ΔH = ΔH_liq in J/mol Fe,
ΔS = ΔS_liq in J/(mol Fe K) and ΔCp = 0. Compare it over the measured
near-melt liquid range; the stability scan is 300–1900 K at 1 bar.
Fit ΔH_liq/1000 with bound ±5 in the same TRF objective and ESPEI ensemble
likelihood. Entropy is derived at every trial. There is no additional
melt residual. If there are no training liquid drops, ΔH_liq=0 because
no training row identifies it; ΔS_liq still follows from equality. The BCC-shape-fixed
arm also sets kBCC=0. Schaefers uses the same H_liq(T) − H_BCC(298 K)
comparison as Morris, including undercooled liquid; all its rows and
the Vollmer fusion and Cp comparisons are unscored.
For the detached XML, add this affine expression to the Fe liquid G
parameter; all other liquid contributions are preserved."""


def table(headings, rows):
    cells = "".join(f"<th>{escape(str(value))}</th>" for value in headings)
    body = "".join("<tr>" + "".join(f"<td>{escape(str(value))}</td>" for value in row) + "</tr>"
                   for row in rows)
    return f"<table><thead><tr>{cells}</tr></thead><tbody>{body}</tbody></table>"


def numeric(value, places=3):
    return f"{value:.{places}f}"


def rmse(rows):
    return float(np.sqrt(np.mean([row["residual"]**2 for row in rows]))) if rows else None


def scores_for(scores, fold, case, **selection):
    return [r for r in scores if r["fold"] == fold and r["case"] == case
            and all(r[key] == value for key, value in selection.items())]


def segmented_grid(lo, hi, cuts):
    bounds = sorted({lo, hi, *(cut for cut in cuts if lo < cut < hi)})
    return [np.linspace(a, np.nextafter(b, a), 241) for a, b in zip(bounds[:-1], bounds[1:], strict=True)]


def draw_thermo(output, fold, scores, curves, plot_cases):
    figure, axes = plt.subplots(2, 3, figsize=(12.8, 6.1), sharex="col", layout="constrained")
    markers_shown, lines_shown = {}, {}
    proberows = scores_for(scores, fold, "vacancy-free", property="CPM")
    for col, (branch, phase, lo, hi) in enumerate(CP_PANELS):
        rows = [r for r in proberows if r["branch"] == branch]
        for name, (title, color, style) in plot_cases.items():
            for ts in segmented_grid(lo, hi, (1042.28732444,)):
                line, = axes[0, col].plot(ts, [curves[fold, name](phase, t)[0][3] for t in ts],
                                          color=color, linestyle=style, label=title)
                lines_shown[title] = line
            if name in ("vacancy-free", "joint-b1.5-f1.5", "melt-central"):
                selected = scores_for(scores, fold, name, branch=branch, property="CPM")
                for source in sorted({r["source"] for r in selected}):
                    group = [r for r in selected if r["source"] == source]
                    axes[1, col].scatter([r["temperature_K"] for r in group],
                                         [r["residual"] for r in group], s=21, color=color,
                                         marker=MARKERS[source], alpha=.75)
        for source in sorted({r["source"] for r in rows}):
            group = [r for r in rows if r["source"] == source]
            markers_shown[source] = axes[0, col].scatter(
                [r["temperature_K"] for r in group], [r["observed"] for r in group],
                c="#181a1b", marker=MARKERS[source], s=23, label=source, zorder=4)
        axes[0, col].set_title(f"{branch} / {phase}")
        axes[1, col].axhline(0, color="#666666", linewidth=.8)
        axes[1, col].set(xlabel="Temperature (K)", xlim=(lo, hi))
    axes[0, 0].set_ylabel("Cp [J/(mol Fe K)]")
    axes[1, 0].set_ylabel("Predicted − observed Cp")
    handles = [*lines_shown.values(), *markers_shown.values()]
    figure.legend(handles=handles, loc="outside upper center", ncols=4, fontsize=8)
    path = output / f"{fold}-cp.png"
    figure.savefig(path, dpi=145)
    plt.close(figure)
    return path


def draw_enthalpy(output, fold, scores, curves, plot_cases):
    figure, axes = plt.subplots(1, 2, figsize=(10.8, 4), layout="constrained")
    for axis, (phase, branch, limits) in zip(axes, ((FCC, "gamma", (1180., 1667.)),
                                                  (BCC, "delta", (1665., 1811.))), strict=True):
        for name, (title, color, style) in plot_cases.items():
            thermo = curves[fold, name]
            ref = thermo(BCC, 298.15)[0][1]
            for ts in segmented_grid(*limits, (1811.,)):
                axis.plot(ts, [(thermo(phase, t)[0][1] - ref) / 1000 for t in ts],
                          color=color, linestyle=style, label=title)
        selected = scores_for(scores, fold, "vacancy-free", branch=branch, property="HM",
                              reference_temperature_K=None)
        for source in sorted({r["source"] for r in selected}):
            group = [r for r in selected if r["source"] == source]
            axis.scatter([r["temperature_K"] for r in group], [r["observed"] / 1000 for r in group],
                         color="#181a1b", marker=MARKERS[source], s=24, label=source, zorder=3)
        axis.set(title=f"{branch} / {phase}", xlabel="Temperature (K)", xlim=limits)
    axes[0].set_ylabel("H(T) − Hα(298.15 K) [kJ/mol Fe]")
    axes[0].legend(fontsize=7)
    axes[1].legend(fontsize=7)
    path = output / f"{fold}-enthalpy.png"
    figure.savefig(path, dpi=145)
    plt.close(figure)
    return path


def draw_morris(output, fold, scores, curves):
    figure, axes = plt.subplots(2, 2, figsize=(10.8, 6.3), sharex="col", layout="constrained")
    overlays = (
        (fold, "installed-seed", "Installed seed", "#747474", "--"),
        (fold + "-morris-holdout", "joint-b1.5-f1.5", "Central vacancies, Morris held out", "#16598a", ":"),
        (fold, "joint-b1.5-f1.5", "Central vacancies, Morris included", "#ae4552", "-"),
        (fold, "bcc-fixed-joint-b1.5-f1.5", "Central vacancies, BCC shape fixed", "#7a488b", "-."),
    )
    if (fold, "melt-central") in curves:
        overlays += (
            (fold + "-morris-holdout", "melt-central", "Imposed melt, Morris held out", "#00776a", ":"),
            (fold, "melt-central", *MELT_CASES["melt-central"]),
        )
    for column, (phase, branch) in enumerate(((BCC, "delta"), (LIQ, "liquid"))):
        axis, residual_axis = axes[:, column]
        for fit_fold, case, title, color, style in overlays:
            selected = scores_for(scores, fit_fold, case, branch=branch, source=MORRIS_SOURCE)
            temperature = [r["temperature_K"] for r in selected]
            thermo = curves[fit_fold, case]
            reference = thermo(BCC, selected[0]["reference_temperature_K"])[0][1]
            for ts in segmented_grid(min(temperature), max(temperature), (1811.,)):
                axis.plot(ts, [(thermo(phase, t)[0][1] - reference) / 1000 for t in ts],
                          color=color, linestyle=style, label=title if ts[0] == min(temperature) else None)
            residual_axis.scatter(temperature, [r["residual"] / 1000 for r in selected],
                                  color=color, marker={"--": "x", ":": "+", "-": "o", "-.": "s"}[style],
                                  s=27, alpha=.8)
        axis.scatter(temperature, [r["observed"] / 1000 for r in selected],
                     color="black", s=23, zorder=4, label="Morris Table 2")
        axis.set_title(f"{branch} / {phase} (phase-constrained)")
        residual_axis.axhline(0, color="#666666", linewidth=.8)
        residual_axis.set_xlabel("Temperature (K)")
    axes[0, 0].set_ylabel("H(T) − Hα(298 K) [kJ/mol Fe]")
    axes[1, 0].set_ylabel("Predicted − observed [kJ/mol Fe]")
    figure.legend(handles=axes[0, 0].get_legend_handles_labels()[0],
                  loc="outside upper center", ncols=3, fontsize=8)
    path = output / f"{fold}-morris.png"
    figure.savefig(path, dpi=145)
    plt.close(figure)
    return path


def draw_levitation(output, fold, scores, curves, reloaded_curves, temperature):
    figure, (axis, residual_axis) = plt.subplots(2, 1, figsize=(9.5, 6.5),
                                               sharex=True, layout="constrained")
    for name, style in (("joint-b1.5-f1.5", PLOT_CASES["joint-b1.5-f1.5"]),
                        ("melt-central", MELT_CASES["melt-central"])):
        title, color, line = style
        selected = scores_for(scores, fold, name, source=SCHAEFERS_SOURCE)
        temperatures = [r["temperature_K"] for r in selected]
        thermo = reloaded_curves[fold, name]
        reference = thermo(BCC, selected[0]["reference_temperature_K"])[0][1]
        for i, ts in enumerate(segmented_grid(min(temperatures), max(temperatures), (1811.,))):
            axis.plot(ts, [(thermo(LIQ, t)[0][1] - reference) / 1000 for t in ts],
                      color=color, linestyle=line, label=title if i == 0 else None)
        residual_axis.scatter(temperatures, [r["residual"] / 1000 for r in selected], color=color)
    axis.scatter(temperatures, [r["observed"] / 1000 for r in selected], color="black",
                 marker="D", s=22, label="Schaefers Table 3", zorder=4)
    for pane in (axis, residual_axis):
        pane.axvline(temperature, color="#999999", linewidth=.8, linestyle="--")
    axis.set(title="Withheld levitation drops, phase-constrained liquid",
             ylabel="Hliq(T) − Hα(298 K) [kJ/mol Fe]")
    axis.legend(fontsize=8)
    residual_axis.axhline(0, color="#666666", linewidth=.8)
    residual_axis.set(xlabel="Temperature (K)", ylabel="Predicted − observed [kJ/mol Fe]")
    path = output / "schaefers-liquid-holdout.png"
    figure.savefig(path, dpi=145)
    plt.close(figure)
    return path


def draw_ferrier(output, fold, scores, reloaded_curves):
    figure, axes = plt.subplots(2, 2, figsize=(10.8, 6.3), sharex="col", layout="constrained")
    overlays = (
        (fold + "-ferrier-holdout", "joint-b1.5-f1.5", "Morris only, fixed liquid", "#ae4552", "-."),
        (fold + "-ferrier-holdout", "melt-central", "Morris only, imposed melt", "#16598a", ":"),
        (fold, "melt-central", "Both sources, imposed melt", "#00776a", "-"),
    )
    for column, (phase, branch) in enumerate(((BCC, "delta"), (LIQ, "liquid"))):
        axis, residual_axis = axes[:, column]
        for fit_fold, case, title, color, style in overlays:
            selected = scores_for(scores, fit_fold, case, branch=branch, role=FERRIER_DROP)
            temperatures = [r["temperature_K"] for r in selected]
            thermo = reloaded_curves[fit_fold, case]
            ref = thermo(BCC, selected[0]["reference_temperature_K"])[0][1]
            for i, ts in enumerate(segmented_grid(min(temperatures), max(temperatures), (1811.,))):
                axis.plot(ts, [(thermo(phase, t)[0][1] - ref) / 1000 for t in ts],
                          color=color, linestyle=style, label=title if i == 0 else None)
            for method, marker in (("A", "^"), ("B", "o")):
                group = [r for r in selected if r["method"] == method]
                residual_axis.scatter([r["temperature_K"] for r in group],
                                      [r["residual"] / 1000 for r in group], color=color, marker=marker, s=23)
        for method, marker in (("A", "^"), ("B", "o")):
            group = [r for r in selected if r["method"] == method]
            axis.scatter([r["temperature_K"] for r in group], [r["observed"] / 1000 for r in group],
                         color="black", marker=marker, s=23, zorder=4, label=f"Figure series {method}")
        axis.set_title(f"{branch} / {phase} (phase-constrained)")
        residual_axis.axhline(0, color="#666666", linewidth=.8)
        residual_axis.set_xlabel("Temperature (K)")
    axes[0, 0].set_ylabel("H(T) − Hα(298.15 K) [kJ/mol Fe]")
    axes[1, 0].set_ylabel("Predicted − observed [kJ/mol Fe]")
    figure.legend(handles=axes[0, 0].get_legend_handles_labels()[0],
                  loc="outside upper center", ncols=3, fontsize=8)
    path = output / f"{fold}-ferrier.png"
    figure.savefig(path, dpi=145)
    plt.close(figure)
    return path


def ferrier_summary(folds, cases, scores):
    summaries, comparisons = [], []
    names = ("joint-b1.5-f1.5", "melt-vacancy-free", "melt-central", "melt-bcc-fixed", "melt-espei")
    for fold in folds:
        for name in names:
            case = cases[fold, name]
            selected = scores_for(scores, fold, name)
            inherited_q = sum(r["Q_term"] for r in selected if r["training"]
                              and r["source"] not in (MORRIS_SOURCE, FERRIER_SOURCE))
            for source in (MORRIS_SOURCE, FERRIER_SOURCE):
                drops = [r for r in selected if r["source"] == source and r["initial"] is None
                         and r["role"] != "author-excluded liquid drop"]
                for phase, branch in ((BCC, "delta"), (LIQ, "liquid")):
                    group = [r for r in drops if r["branch"] == branch]
                    offset = case.get("liquid_offset", {}).get("delta_H_J_mol")
                    summaries.append((fold, name, source, branch, "fit" if group[0]["training"] else "held out",
                                      len(group), numeric(rmse(group), 1),
                                      numeric(np.mean([r["residual"] for r in group]), 1),
                                      sum(r["stable_phase_at_T"] == phase for r in group),
                                      numeric(inherited_q), numeric(offset, 1) if offset is not None else "—"))
            if name == "melt-central":
                for row in selected:
                    if row["source"] == FERRIER_SOURCE and row["role"] != FERRIER_DROP:
                        comparisons.append((fold, row["role"], row["branch"], numeric(row["temperature_K"], 2),
                                            numeric(row["observed"], 1), numeric(row["prediction"], 1),
                                            numeric(row["residual"], 1)))
    summary = table(("Fold", "Case", "Acquisition", "Branch", "Use", "N", "RMSE", "Mean residual",
                     "N on stable branch", "Q on inherited solid rows", "ΔH liquid"), summaries)
    secondary = table(("Fold", "Comparison (melt-central)", "Branch", "T (K)", "Observation",
                       "Prediction", "Residual"), comparisons)
    return f"""<h2>Ferrier–Olette refit and reciprocal source holdouts</h2>
<p>Seven δ and 15 liquid digitized drops, from one acquisition. Series A used sealed
helium capsules and a thermocouple; B used a blackbody container and a pyrometer.
The apparatus pressure was 2666.45 Pa, with unknown internal A-capsule pressure.
Some liquid specimens showed O/N pickup and the markers lack assay assignments.
The solid relationship to Olette–Ferrier (1959) remains unresolved. The γ regression has
no individually assigned drop rows here. No temperature-scale correction is applied.</p>
<p>The unsuffixed folds score both acquisitions. <code>-ferrier-holdout</code> scores
Morris only (the previous objective); <code>-morris-holdout</code> scores Ferrier–Olette
only. Each pair retains its high-temperature Cp split. The held-out liquid drops never
determine the offset for their own fold. Schaefers is always withheld. Enthalpies,
RMSE and mean residual (predicted minus observed) are in J/mol Fe.</p>
{summary}
<p>The 1937 °C marker lies above the 1836 °C end of the fitted source interval and
was omitted by the authors. Its phase-constrained prediction is extrapolation. The γ→δ
and fusion heats are reductions at adopted temperatures from the same paper's fitted
lines, so they are secondary comparisons. None of these three rows contributes to either
the fit or the drop RMSE. The paper's regression scatter is not point uncertainty.</p>
{secondary}"""


def morris_summary(folds, cases, scores):
    rows = []
    for fold in folds:
        for name in ("installed-seed", "vacancy-free", "joint-b1.5-f1.5",
                     "bcc-fixed-vacancy-free", "bcc-fixed-joint-b1.5-f1.5", *MELT_CASES):
            if (fold, name) not in cases:
                continue
            case = cases[fold, name]
            transition = case["transitions"][2]
            selected = scores_for(scores, fold, name)
            drops = [r for r in selected if r["source"] == MORRIS_SOURCE and r["initial"] is None]
            delta = [r for r in drops if r["branch"] == "delta"]
            liquid = [r for r in drops if r["branch"] == "liquid"]
            fusion, = [r for r in selected if r["source"] == MORRIS_SOURCE and r["initial"] == BCC]
            inherited_q = sum(r["Q_term"] for r in selected if r["training"] and r["source"] != MORRIS_SOURCE)
            rows.append((fold, (PLOT_CASES | MELT_CASES)[name][0], numeric(inherited_q), numeric(rmse(delta), 1),
                         numeric(rmse(liquid), 1), sum(r["stable_phase_at_T"] != BCC for r in delta),
                         sum(r["stable_phase_at_T"] != LIQ for r in liquid),
                         numeric(transition["T_K"]) + (" (imposed)" if transition.get("imposed") else ""),
                         numeric(fusion["prediction"], 1),
                         numeric(transition["latent_H_J_mol"], 1)))
    return table(("Fold", "Case", "Q excluding Morris", "δ H RMSE", "Liquid H RMSE",
                  "δ drops outside stable δ (of 5)", "Liquid drops outside stable liquid (of 14)",
                  "Melt T (K)", "ΔH fusion at 1808 K", "ΔH fusion at crossing"), rows)


def draw_stability(output, fold, cases, curves, reloaded_curves, exports, plot_cases):
    figure = plt.figure(figsize=(11.8, 7.2), layout="constrained")
    grid = figure.add_gridspec(3, 2, height_ratios=[.85, 1.45, 1.5])
    strip, overview, low, high = (figure.add_subplot(grid[0, :]), figure.add_subplot(grid[1, :]),
                                  figure.add_subplot(grid[2, 0]), figure.add_subplot(grid[2, 1]))
    references = [row["selected_reference_K"] for row in cases[fold, "vacancy-free"]["transitions"]]
    for ix, name in enumerate(plot_cases):
        exported = exports.get(f"{fold}/{name}.xml")
        transitions = exported["reloaded_crossings"] if exported else cases[fold, name]["transitions"]
        bounds = [300, *[row["T_K"] for row in transitions], 1900]
        for a, b, shade in zip(bounds[:-1], bounds[1:], ("#aecce4", "#eacfa1", "#aecce4", "#d3e7c2"), strict=True):
            strip.barh(ix, b - a, left=a, height=.8, color=shade, edgecolor="#657380")
    for temperature in references:
        strip.scatter(temperature, len(plot_cases) - .3, marker="D", c="black", s=13)
    strip.set(yticks=range(len(plot_cases)), yticklabels=[value[0] for value in plot_cases.values()],
              xlim=(300, 1900), title="Pure Fe stable phase sequence at 1 bar: α (blue), γ (tan), δ (blue), liquid (green)")
    limits = [(300, 1900, -3500, 3800), (1155, 1220, -36, 36), (1635, 1835, -180, 160)]
    for axis, (lo, hi, bottom, top) in zip((overview, low, high), limits, strict=True):
        for name, (title, color, style) in plot_cases.items():
            evaluate = reloaded_curves.get((fold, name), curves[fold, name])
            for ts in segmented_grid(lo, hi, (1042.28732444, 1811.)):
                for phase, alpha, symbol in ((FCC, 1., "γ−BCC"), (LIQ, .42, "liq−BCC")):
                    axis.plot(ts, [evaluate(phase, t)[0][0] - evaluate(BCC, t)[0][0] for t in ts],
                              color=color, linestyle=style, alpha=alpha, label=f"{title}: {symbol}")
        axis.scatter(references, np.zeros(3), marker="D", c="black", s=16, zorder=3)
        axis.axhline(0, color="#999999", linewidth=.75)
        axis.set(xlim=(lo, hi), ylim=(bottom, top), xlabel="Temperature (K)")
    overview.set(ylabel="ΔG [J/mol Fe]", title="Benz–Elliott selected temperatures (◆); γ−BCC solid-color tint, liquid−BCC pale tint")
    strip.set_ylim(-.65, len(plot_cases))
    for index, (lo, hi, bottom, top) in enumerate(limits[1:], 1):
        overview.add_patch(Rectangle((lo, bottom), hi-lo, top-bottom, fill=False, zorder=10,
                                     linestyle="--", linewidth=1.2, edgecolor="#363d48"))
        overview.annotate(str(index), (lo, top), xytext=(4, 5), textcoords="offset points")
    low.set(title="1. α → γ", ylabel="ΔG [J/mol Fe]")
    high.set(title="2. γ → δ and melting")
    path = output / f"{fold}-stability.png"
    figure.savefig(path, dpi=145)
    plt.close(figure)
    return path


def draw_occupancy(output, fold, curves, benchmarks):
    figure, axes = plt.subplots(1, 2, figsize=(10.4, 4.05), layout="constrained")
    for axis, phase, bounds in zip(axes, (BCC, FCC), ((1050, 1811), (1184, 1667)), strict=True):
        for ts in segmented_grid(*bounds, (1184.15, 1665.15) if phase == BCC else ()):
            for s, color in zip((0, 1.5, 3), ("#4477aa", "#aa3377", "#228833"), strict=True):
                name = f"joint-b{s:g}-f{s:g}"
                axis.semilogy(ts, [1e6 * curves[fold, name](phase, t)[1] for t in ts],
                              color=color, label=f"S/R = {s:g}" if ts[0] == bounds[0] else None)
        if phase == BCC:
            for filename, data in benchmarks.items():
                if data["output"] == "VACANCY_FRACTION_ESTIMATE":
                    axis.scatter(data["conditions"]["T"], 1e6 * data["values"][0][0][0],
                                 marker="x", color="black",
                                 label=f"{'Schaefer' if 'Schaefer' in filename else 'Matter'} (conditional)")
        axis.set(title=f"{phase}: per Fe site", xlabel="Temperature (K)", ylabel="Vacancy fraction (ppm)")
        axis.legend(fontsize=8)
    path = output / "occupancy.png"
    figure.savefig(path, dpi=145)
    plt.close(figure)
    return path


def write_report(output, expressions, results, scores, curves, reloaded_curves, benchmarks):
    cases = {(case["fold"], case["name"]): case for case in results["cases"]}
    folds = list(dict.fromkeys(fold for fold, _ in cases))
    main = folds[0]
    morris_folds = [fold for fold, selection in results["folds"].items()
                    if selection["train_morris"] and not fold.endswith("-ferrier-holdout")]
    ferrier = results["includes_ferrier"]
    melt = results.get("melt_constraint")
    plot_cases = dict(PLOT_CASES)
    if melt:
        plot_cases["melt-central"] = MELT_CASES["melt-central"]
    plots = []
    for fold in folds:
        plots.extend((draw_thermo(output, fold, scores, curves, plot_cases),
                      draw_enthalpy(output, fold, scores, curves, plot_cases),
                      draw_stability(output, fold, cases, curves, reloaded_curves,
                                     results["XML_checks"], plot_cases)))
    plots.extend(draw_morris(output, fold, scores, curves) for fold in morris_folds)
    if ferrier:
        plots.extend(draw_ferrier(output, fold, scores, reloaded_curves) for fold in morris_folds)
    if melt:
        plots.append(draw_levitation(output, main, scores, curves, reloaded_curves, melt["temperature_K"]))
    plots.append(draw_occupancy(output, main, curves, benchmarks))
    hot = {"braun-holdout": "Braun–Kohlhaas (archival)", "cezairliyan-holdout": "Cezairliyan–McClure"}
    leading, fit_rows, profiles, enthalpy_rows, shrinkage_rows = [], [], [], [], []
    for fold in folds:
        initial = cases[fold, "vacancy-free"]
        central = cases[fold, "joint-b1.5-f1.5"]
        fixed = cases[fold, "fixed-b1.5-f1.5"]
        held = hot[fold.removesuffix("-morris-holdout").removesuffix("-ferrier-holdout")]
        delta = lambda name: rmse(scores_for(scores, fold, name, branch="delta", property="CPM", source=held))
        gamma = lambda name: rmse(scores_for(scores, fold, name, branch="gamma", property="CPM", source=held))
        leading.append((fold, held, numeric(initial["Q"]), numeric(fixed["Q"]), numeric(central["Q"]),
                        f"{delta('vacancy-free'):.3f} → {delta(central['name']):.3f}",
                        f"{gamma('vacancy-free'):.3f} → {gamma(central['name']):.3f}"))
        matched = (("vacancy-free", "4 coefficients: no vacancies"),
                              ("joint-b1.5-f1.5", "4 coefficients: central vacancies"),
                              ("bcc-fixed-vacancy-free", "3 coefficients: no vacancies"),
                              ("bcc-fixed-joint-b1.5-f1.5", "3 coefficients: central vacancies"))
        if melt:
            matched += tuple((name, style[0]) for name, style in MELT_CASES.items() if (fold, name) in cases)
        for suffix, label in matched:
            case = cases[fold, suffix]
            phase_wrong = [row for row in scores_for(scores, fold, suffix, branch="delta", property="CPM")
                           if row["stable_phase_at_T"] != BCC]
            shrinkage_rows.append((fold, label, numeric(case["Q"]), numeric(delta(suffix)), numeric(gamma(suffix)),
                                   *(numeric(row["T_K"]) for row in case["transitions"]), len(phase_wrong)))
            enthalpy_groups = (("Anderson–Hultgren (archival)", "gamma"),
                               ("Orr–Chipman (evaluated)", "delta"),
                               ("Braun–Kohlhaas (archival)", "gamma–delta"))
            enthalpy_rows.append((fold, label, *(numeric(rmse(scores_for(scores, fold, suffix,
                                    branch=branch, property="HM", source=source)), 1)
                                    for source, branch in enthalpy_groups),
                                 numeric(case["transitions"][1]["latent_H_J_mol"], 1)))
        for (label, name), case in cases.items():
            if fold != label:
                continue
            coefficients = list(case["coefficients"].values())[:4]
            offsets = ()
            if melt:
                liquid = case.get("liquid_offset")
                offsets = (("—", "—") if liquid is None else
                           (numeric(liquid["delta_H_J_mol"]), numeric(liquid["derived_delta_S_J_mol_K"])))
            fit_rows.append((fold, name, numeric(case["Q"]), *(numeric(x) for x in coefficients), *offsets,
                              *(numeric(row["T_K"]) for row in case["transitions"])))
            if name.startswith("joint-"):
                profiles.append((fold, name, numeric(case["Q"], 5),
                                 numeric(delta(name)), numeric(gamma(name)),
                                 numeric(case["occupancy_ppm"][BCC]["1750.0"]),
                                 numeric(case["occupancy_ppm"][FCC]["1500.0"])))
    overview = table(("Fold", "Whole high-T Cp holdout", "Q: no vacancy", "Q: fixed host",
                      "Q: joint", "δ Cp holdout RMSE", "γ Cp holdout RMSE"), leading)
    shrinkage = table(("Fold", "Host release", "Q", "δ Cp holdout RMSE", "γ Cp holdout RMSE",
                       "T α→γ", "T γ→δ", "T δ→liquid", "δ Cp points outside stable δ (all sources)"), shrinkage_rows)
    enthalpies = table(("Fold", "Host release", "γ drop H RMSE", "Evaluated δ H RMSE",
                        "Braun γ→δ ΔH absolute error at reported T", "Predicted γ→δ ΔH at coexistence"),
                       enthalpy_rows)
    offset_headings = ("ΔH liquid (J/mol Fe)", "Derived ΔS liquid (J/(mol Fe K))") if melt else ()
    parameters = table(("Fold", "Case", "Q", "k BCC", "k FCC", "bG", "bS", *offset_headings,
                        "T α→γ", "T γ→δ", "T δ→liquid"), fit_rows)
    profile_table = table(("Fold", "Case", "Q", "δ Cp holdout RMSE", "γ Cp holdout RMSE",
                           "BCC ppm at 1750 K", "FCC ppm at 1500 K"), profiles)
    data_rows = []
    for fold in folds:
        constrained_rows = {(r["file"], r["index"]): r for r in scores_for(scores, fold, "melt-central")}
        for row in scores_for(scores, fold, "joint-b1.5-f1.5"):
            match, = [other for other in scores_for(scores, fold, "vacancy-free",
                                                    file=row["file"], index=row["index"])]
            constrained = constrained_rows.get((row["file"], row["index"]))
            offset_residual = (numeric(constrained["residual"]), constrained["stable_phase_at_T"]) if melt else ()
            method = (row["method"] or "—", row["pressure_Pa"] or "—") if ferrier else ()
            data_rows.append((fold, f"{row['file']} #{row['index']}", row["branch"],
                              row["property"], *method, numeric(row["temperature_K"]), numeric(row["observed"]),
                              numeric(match["residual"]), numeric(row["residual"]), row["stable_phase_at_T"],
                              *offset_residual,
                              numeric(row["sigma_effective"]) if row["training"] else "—",
                              (constrained or row)["role"] if not row["training"] else "fit"))
    offset_columns = ("Imposed-melt residual", "Stable phase in imposed-melt model") if melt else ()
    method_columns = ("Source method", "Ferrier apparatus pressure (Pa)") if ferrier else ()
    data_table = table(("Fold", "Dataset row", "Branch", "Property", *method_columns, "T (K)", "Observation",
                        "Vacancy-free residual", "Joint residual", "Stable phase in joint model",
                        *offset_columns, "σ effective", "Role"), data_rows)
    comparisons = []
    for filename, data in benchmarks.items():
        vals = np.asarray(data["values"]).ravel()
        values = ", ".join(f"{value:g}" for value in vals) if len(vals) <= 3 else f"{len(vals)} archived values"
        comparisons.append((filename, values, data.get("comments", "")))
    images = "".join(f'<figure><img alt="{escape(plot.stem)}" src="data:image/png;base64,'
                     f'{b64encode(plot.read_bytes()).decode()}"><figcaption>{escape(plot.stem)}</figcaption></figure>'
                     for plot in plots)
    sensitivity = []
    for fold in folds:
        initial = cases[fold, "vacancy-free"]
        central = cases[fold, "joint-b1.5-f1.5"]
        empty = cases[fold, "empty-2T"]
        alternative = cases[fold, "alternative-enthalpies"]
        changed = [row["T_K"] - zero["T_K"] for row, zero in zip(central["transitions"], initial["transitions"], strict=True)]
        barrier = [row["T_K"] - zero["T_K"] for row, zero in zip(empty["transitions"], central["transitions"], strict=True)]
        sensitivity.append((fold, ", ".join(map(numeric, changed)), ", ".join(map(numeric, barrier)),
                            numeric(alternative["occupancy_ppm"][FCC]["1500.0"])))
    sensitivity_table = table(("Fold", "Central joint minus vacancy-free ΔT (K), α→γ/γ→δ/melt",
                               "2T empty barrier minus central ΔT (K)", "Alternative enthalpy FCC ppm at 1500 K"),
                              sensitivity)
    terms = "\n\n".join(f"{phase}: {expression}" for phase, expression in expressions.items())
    source_json = json.dumps(results["source_files"], ensure_ascii=False, indent=2)
    main_reference = cases[main, "vacancy-free"]
    main_joint = cases[main, "joint-b1.5-f1.5"]
    alternate_joint = cases[folds[1], "joint-b1.5-f1.5"]
    guarded = cases[main, "bcc-fixed-joint-b1.5-f1.5"]
    entropies = [case for (fold, name), case in cases.items() if fold == main and name.startswith("joint-")]
    bcc_ppm = sorted(case["occupancy_ppm"][BCC]["1750.0"] for case in entropies)
    fcc_ppm = sorted(case["occupancy_ppm"][FCC]["1500.0"] for case in entropies)
    if morris_folds:
        held_case = main + "-morris-holdout"

        def morris_error(fold, branch):
            return rmse(scores_for(scores, fold, main_joint["name"], source=MORRIS_SOURCE, branch=branch))

        fusion, = scores_for(scores, main, main_joint["name"], source=MORRIS_SOURCE, branch="delta–liquid")
        fusion_input = output / "inputs" / "datasets" / results["source_files"][fusion["file"]]["path_from_unary_Fe"]
        fusion_interval = json.loads(fusion_input.read_text())["source"]["confidence_95_half_width_J_per_mol_Fe"]

        lead = f"""<p><strong>Adding the Morris drops changes the fitted δ enthalpy and exposes
the tension with stable melting.</strong> In the main central-vacancy arm, the δ drop RMSE
changes from {morris_error(held_case, 'delta'):.1f} (Morris held out) to
{morris_error(main, 'delta'):.1f} J/mol Fe (included); the predicted melt shifts from
{cases[held_case, main_joint['name']]['transitions'][2]['T_K']:.2f} to
{main_joint['transitions'][2]['T_K']:.2f} K. With BCC shape fixed, it is
{guarded['transitions'][2]['T_K']:.2f} K. The fixed liquid still has
{morris_error(main, 'liquid'):.1f} J/mol Fe RMSE against the Morris liquid drops.
Neither the liquid coefficients nor the melt temperature were fitted.</p>"""
        enthalpy_note = """<p>Enthalpies are in J/mol Fe. Orr’s δ column is evaluated and
the Braun latent heat remains archival in this fit. The Morris table below isolates the
direct drop observations from those comparisons.</p>"""
        morris_holdout = (
            "retains Ferrier–Olette and the same Cp split. Q excluding Morris includes Ferrier–Olette."
            if ferrier else "retains the same solid objective and Cp holdout."
        )
        morris_section = f"""<h2>Morris drop enthalpy and fusion</h2>
<p>RI 6723, Table 2: rows 1–5 are δ and rows 8–21 are liquid, including both
1869 K drops. Rows 6, 7 and 22 were partly molten and are excluded. Both branches
share the sample ingot, apparatus calibration and α reference. Each paired
<code>-morris-holdout</code> fold omits the entire acquisition and {morris_holdout}
Scores for included drops are in-sample.</p>
{morris_summary(folds, cases, scores)}
<p>Enthalpy scores and fusion heats are in J/mol Fe. The Morris Table 3
estimate at {fusion['temperature_K']:g} K is {fusion['observed']:.1f} ± {fusion_interval:.1f}
J/mol Fe (reported 95% confidence interval). It is derived from Table 2.
The 1808 K point was adopted for the source's pyrometer calibration.
Phase-constrained drop predictions are shown even outside the model’s equilibrium field.</p>"""
        first_priority = """Test an independent δ and liquid drop series, starting
with Ferrier–Olette after checking overlap with their 1959 work. Use whole-acquisition
holdouts to test whether the separate liquid enthalpy bias is reproducible. Before
adding host flexibility, review both branch enthalpies jointly with fusion heat
and stable melting; a lower phase-constrained δ error can accompany early melting."""
    else:
        lead = f"""<p><strong>Matched occupied and explicit-vacancy fits.</strong>
With both host slopes free, the central arm changes main-fold Q from
{main_reference['Q']:.3f} to {main_joint['Q']:.3f}. Its predicted melting point is
{main_joint['transitions'][2]['T_K']:.2f} K in the main fold and
{alternate_joint['transitions'][2]['T_K']:.2f} K in the reverse fold.
Fixing the BCC host slope gives {guarded['transitions'][2]['T_K']:.2f} K
without fitting the melt.</p>"""
        enthalpy_note = """<p>Enthalpies are in J/mol Fe. Orr’s δ column is evaluated;
the Braun latent heat is an archival comparison.</p>"""
        morris_section = ""
        first_priority = """Check the high-T δ source disagreement with primary
Braun–Kohlhaas pages and independent δ drop enthalpies (Morris and Olette–Ferrier).
Compare phase-resolved Cp and H jointly with whole-source holdouts and melting held out."""
    melt_equations = ""
    melt_note = "The melt point is a check, together with the two vacuum pulse plateaus;"
    if melt:
        temperature = melt["temperature_K"]
        melt_equations = MELT_EQUATIONS.format(temperature=temperature)
        melt_note = """The melt point is an imposed equality for the liquid-offset arms and a check
for the fixed-liquid controls. The two vacuum pulse plateaus remain comparisons;"""
        reference_name = "melt-central"
        central = cases[main, reference_name]
        delta = scores_for(scores, main, reference_name, source=MORRIS_SOURCE, branch="delta")
        liquid = scores_for(scores, main, reference_name, source=MORRIS_SOURCE, branch="liquid")
        vollmer = scores_for(scores, main, reference_name, source="Vollmer–Kohlhaas–Braun")
        vollmer_fusion, = [row for row in vollmer if row["property"] == "HM"]
        vollmer_cp = [row for row in vollmer if row["property"] == "CPM"]
        fusion_file = results["source_files"][vollmer_fusion["file"]]["path_from_unary_Fe"]
        vollmer_interval = json.loads((output / "inputs" / "datasets" / fusion_file).read_text()
                                     )["source"]["reported_uncertainty_J_mol"]
        stable_delta = sum(r["stable_phase_at_T"] == BCC for r in delta)
        lead = f"""<p><strong>The central fit balances both enthalpy branches at an imposed
{temperature:g} K melt.</strong> In the Braun holdout, the fixed-liquid central fit’s Morris
δ/liquid RMSE of {morris_error(main, 'delta'):.1f}/{morris_error(main, 'liquid'):.1f} becomes
{rmse(delta):.1f}/{rmse(liquid):.1f} J/mol Fe with the liquid offset. Stable δ covers
{stable_delta} of {len(delta)} measured δ drops. The offset leaves liquid Cp unchanged.
Melting at the selected temperature is a calibration constraint.</p>"""
        holdout_offset = "fitted to Ferrier–Olette alone" if ferrier else "fixed to zero"
        morris_section += f"""<p>Central TRF liquid enthalpy offset in the main fold:
{central['liquid_offset']['delta_H_J_mol']:.1f} J/mol Fe. In the paired Morris holdout it is
{holdout_offset}. The observed liquid drop at 1808 K is below the selected crossing;
its liquid branch assignment is retained for the enthalpy comparison.</p>
<p>Vollmer’s fusion check at {vollmer_fusion['temperature_K']:g} K is
{vollmer_fusion['observed']:.0f} ± {vollmer_interval:g} J/mol Fe (reported uncertainty), versus
{vollmer_fusion['prediction']:.1f} for the main central fit. The preliminary Braun
fusion value and this follow-up do not establish independent acquisitions.
Vollmer’s {vollmer_cp[0]['observed']:g} J/(mol Fe K) liquid plateau is one measurement
reported at three temperatures; the model spans
{min(row['prediction'] for row in vollmer_cp):.3f}–{max(row['prediction'] for row in vollmer_cp):.3f}
J/(mol Fe K) there. Neither check is fitted.</p>"""
        levitation_rows = []
        for fold in folds:
            for name in ("joint-b1.5-f1.5", "melt-central", "melt-espei"):
                if (fold, name) not in cases:
                    continue
                rows = scores_for(scores, fold, name, source=SCHAEFERS_SOURCE)
                undercooled = [r for r in rows if r["temperature_K"] < temperature]
                superheated = [r for r in rows if r["temperature_K"] > temperature]
                levitation_rows.append((fold, (plot_cases | MELT_CASES)[name][0],
                                        numeric(rmse(rows), 1), numeric(rmse(undercooled), 1),
                                        numeric(rmse(superheated), 1),
                                        numeric(np.mean([r["residual"] for r in rows]), 1)))
        levitation = table(("Fold", "Fit", "All 9 RMSE", "Undercooled 6 RMSE",
                            "Above melt 3 RMSE", "All mean residual"), levitation_rows)
        morris_section += f"""<h2>Independent liquid enthalpy check</h2>
<p>Schaefers et al. (1995), Table 3 measured column: all nine Fe drops are
excluded from the objective. Six were undercooled; the remaining three are
above the selected melt, including two beyond the top Morris temperature.
The numbers are J/mol Fe on the printed solid 298 K reference; the apparatus
correction in Eq. 13 uses 298.15 K. The adopted pyrometer melt fixed point
is not an independent melting observation. The paper reports ±5% overall
accuracy. Neither the Barin comparisons nor the Barth replots from Fig. 4
are included.</p>{levitation}"""
        first_priority = """Verify Ferrier–Olette against the 1959 paper for a second
absolute δ branch. On the liquid side, audit Barth’s primary drops and quantify
the difference from both Morris and the withheld Schaefers series without
reusing the Schaefers replot. Use the resulting common-reference comparisons to
test fusion heat and decide whether the local affine correction is sufficient."""
    ferrier_section = ""
    if ferrier:
        ferrier_section = ferrier_summary(folds, cases, scores)
        first_priority = """Audit Barth’s primary liquid drops and recover the Olette–Ferrier
1959 run identifiers. Test the cross-source liquid level and temperature trend on complete
acquisitions before releasing liquid Cp or introducing another temperature-dependent term."""
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8"><title>Fe BCC/FCC vacancy refit</title>
<style>{HTML_STYLE}</style><body><h1>Joint BCC/FCC Fe vacancy refit</h1>{lead}
<p>Across the entropy grid, BCC spans {bcc_ppm[0]:.1f}–{bcc_ppm[-1]:.1f} ppm at 1750 K
and FCC {fcc_ppm[0]:.1f}–{fcc_ppm[-1]:.1f} ppm at 1500 K. The calorimetry does not
resolve which vacancy population is correct.</p>
<p>Detached, unapproved unary assessment. The central entropy arm is a specified comparison, not
a selected estimate. Total Q is comparable only within one fold. The installed seed has prior historical data exposure; holdouts here are
out of the stated objective, not blinded against the historical assessment.</p>{overview}
<p>The main fold trains on the primary pulse data and withholds Braun’s archival data.
The reverse fold is a sensitivity because the archived Braun points lack a verified pixel/replicate map.
It admits Braun’s γ/δ Cp only and excludes all Cezairliyan Cp. The α/γ Rogez record was repaired at the
source: the old file used gross sample-plus-apparatus Cp. The corrected specimen-only rows and its
three α→γ latent heat measurements enter both folds; its exact λ peak is comparison only.
Desai’s δ curve reuses the pulse data; Orr’s H is evaluated; neither counts as independent
δ enthalpy validation. Anderson’s individual-temperature entries are an archival γ check.</p>
<h2>Equations, scales and reference</h2><pre>{escape(EQUATIONS + (MORRIS_EQUATIONS if morris_folds else '') + (FERRIER_EQUATIONS if ferrier else '') + melt_equations)}</pre>
<details><summary>Exact occupied baseline Gibbs expressions, including fixed magnetic, vibrational and two-state terms</summary>
<pre>{escape(terms)}</pre></details>
<h2>Fit results and phase boundaries</h2>{shrinkage}
<p>Cp errors are in J/(mol Fe K); temperatures are in K. The unrestrained
fits compare phase-constrained δ predictions against Cp even when their
own equilibrium predicts liquid. Those points do not validate the stable
δ field. Freezing the BCC host slope isolates the extent to which smooth
host extrapolation, rather than vacancy physics, drove the melting error.</p>
{enthalpies}{enthalpy_note}{morris_section}{ferrier_section}
<details><summary>All fitted coefficients and crossings</summary>{parameters}</details>
<p>Temperatures are the model’s roots, not the temperatures where the residuals are evaluated.
The solid comparison temperatures are in the fit even when their latent heat is withheld.
{melt_note} no pressure
correction is inferred between a vacuum pulse and the model’s pressure-independent condensed phases.</p>
<h2>Vacancy and empty-lattice sensitivity</h2>{sensitivity_table}{profile_table}
<p>Formation enthalpies: BCC uses the De Schepper preferred PM and fully ordered
reductions, FCC uses Schaefer’s trapping reduction. The alternative uses De Schepper’s
alternate PM reduction and Matter’s γ angular-correlation reduction. This is a source
sensitivity, not an independent estimate of δ enthalpy or a calibrated posterior. Li and
Schneider compare magnetic contributions only. The conditional melting-vacancy values
depend on assumptions about capture or divacancies and do not validate absolute x.
The stable windows, extrapolated phase probes, and seed control parity are kept in the run
evidence. FCC/δ total formation entropy and independent δ formation enthalpy remain unresolved.</p>
<details><summary>Archival defect and melt benchmarks</summary>
{table(("Input JSON", "As encoded", "Basis / limitation"), comparisons)}</details>
<h2>Thermochemistry and stable phase diagrams</h2>
<p>Unconnected markers are experimental series or qualified archival/evaluated checks.
Residual points are prediction minus observed. The stability panes repeat the overview’s
condensed phase set, pressure and fixed-point markers. Lines are broken at model branch cuts;
there is no interpolation through either allotropic transition. The stability diagrams use
the reloaded XML energies at the relaxed occupancies for exported cases; the installed
seed and fixed-host overlay use their evaluated equations. The reloaded crossing checks
also use an independent native composition grid: the default isolated phase grid can
miss sub-ppm vacancy minima at α→γ.</p>{images}
<h2>Ranked improvements</h2>
<ol><li>{first_priority}</li>
<li>Recover independent high-temperature transition calorimetry from Sale–Normanton and
Cezairliyan–McClure (1975). Test the γ→δ latent heat and transition without reusing the
same selected fixed point for validation.</li>
<li>Constrain the phase-specific defect free energies before releasing entropy. Compare
Sandberg’s BCC magnetic model and direct γ/δ defect evidence to separate temperature-dependent
magnetic entropy from the vibrational and capture contributions. Check occupancies and both
solid transition temperatures while retaining the vacancy-free comparator.</li></ol>
<details><summary>All thermochemical observations, fitted weights and residuals</summary>{data_table}</details>
<details><summary>XML parity, seed controls, software and input checksums</summary>
<pre>{escape(json.dumps({key: results[key] for key in ('XML_checks', 'control_parity', 'software', 'seed_sha256')}, indent=2))}
{escape(source_json)}</pre></details>
<h2>Replay</h2><p>From a checkout with the assessment dependencies installed, set
<code>bundle</code> to this run’s directory. The run snapshots each input, including
the model-selection document. Use a fresh output directory. The same script also accepts
the original dataset tree rooted at <code>datasets/1-unary/Fe</code>.</p>
<pre>PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 PYTHONPATH=. python "$bundle/inputs/FE-fit-joint-vacancies.py" \\
  --datasets "$bundle/inputs/datasets" --seed "$bundle/inputs/seed.xml" \\
  --control "$bundle/inputs/control"{' --include-morris' if morris_folds else ''}{' --constrain-melt' if melt else ''}{' --include-ferrier' if ferrier else ''} \\
  --output /path/to/new-run</pre>
<p>The manifest hashes the exported XML, inputs, plots, traces and report. Full weighted residuals
and coefficients are in <code>residuals.csv</code> and <code>results.json</code>.
XML parity is for this unary trial and does not establish suitability in Fe–C.</p></body></html>"""
    (output / "report.html").write_text(html)
