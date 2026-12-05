# Detached BCC/FCC Fe vacancy refit: model and evidence

## Frozen-Cp Gibbs-energy review

Start from the six vacancy-free Desai evaluated folds. In each fold, lock
its named `VBCCCP` and `VFCCCP` values, the underlying native terms, and
liquid Cp. Preserve BCC as a single occupied Gibbs function for α and δ;
its 298.15 K H/S reference stays fixed. Refit only `VFCCG`, `VFCCS`, and
`VLIQH`, using the unchanged Desai objective with the Cp terms as constants.
Derive liquid entropy by equality with δ at Benz–Elliott's 1809.15 K.
These are affine terms, so they cannot redistribute enthalpy as a function
of temperature within an occupied phase. In particular, the FCC enthalpy
increment is \(b_G+1400\,\mathrm K\,b_S\), and has opposite signs in the two
solid latent heats. The liquid increment shifts liquid drops and fusion
by the same amount; the derived entropy preserves melting.

First verify row-wise predictions, weights, training roles and \(Q\) against
the matching parent. Compare the deterministic energy-only fit with an
ESPEI run in the main fold, a solve with the two exact solid anchors, and
fixed central vacancy thermodynamics with and without reoptimizing the
three host terms. The vacancy comparison uses the same occupied shapes
and can alter relaxed Cp. The corresponding no-vacancy comparison must
preserve Cp pointwise. Check native/XML thermodynamics at the observed
rows, the α reference and native branch boundaries. Keep reciprocal
Morris/Ferrier and Braun/pulse splits, with Schaefers and Vollmer unscored.
Treat the fusion-matching liquid H displacement as a diagnostic evaluated
on the existing rows. It supplies no extra training term.

The earlier flexible-shape trial is documented below.

## Joint vacancy refit

**Question.** Do thermal Fe-site vacancies add predictive information to a
matched refit of the occupied α/δ BCC and γ FCC thermochemistry? The trial
starts from the occupied LC-steels endmembers, not from a new absolute
reference. Pure liquid Fe supplies an unchanged stability comparator.

## Model

- Freeze the seed lattice Einstein temperatures (effective vibrational
  frequencies), corrected-engine Xiong magnetic terms (bulk magnetic
  ordering), and the FCC two-state Gibbs term (magnetic excitation, in
  Gibbs form). Preserve the seed electronic and anharmonic polynomial as
  the initial shape. Use the same engine and frozen contributions in every
  arm; there is no fit of the Curie anomaly, the FCC excitation spectrum,
  or separate electronic and dilational effects.
- Allow one smooth correction \(k_\phi T/1500\,\mathrm K\) to each
  occupied Cp. A term linear in T captures a leading Sommerfeld electronic
  contribution and can absorb leading high-temperature dilational/
  anharmonic discrepancies; it is an effective slope correction, not
  identification of either mechanism. The corrected Rogez α/γ and
  Cezairliyan–McClure γ/δ measurements give the comparison range
  (800–1800 K). Preserve the seed BCC H and S at 298.15 K by using
  \(-k_\phi(T-298.15)^2/(2\cdot1500)\) in G. Release FCC relative
  intercept and slope about 1400 K to calibrate α→γ and γ→δ with a
  fixed common reference. Neither this approximation nor the
  extrapolated FCC model re-assesses third-law behavior.
- Add an ideal mixing entropy on the **Fe** sublattice, a positive
  empty-lattice energy \(A\), and one CEF interaction \(L=G_f-A\) per
  phase. This reproduces the prescribed isolated-defect Gibbs energy in
  the dilute limit after normalizing by the occupied fraction. The
  interstitial sublattice stays all VA. Ignore defect clusters and
  pressure derivatives. BCC uses the same cubic magnetic interpolation
  and De Schepper enthalpy reductions as `vacancies-001`; extending the
  PM BCC limit into δ is an assumption. The independent Schaefer γ
  trapping reduction is a conditional enthalpy proxy for FCC, not
  a direct \(G_f\) or absolute occupancy measurement. Use a constant
  FCC enthalpy and entropy over the measured γ window; predictions
  outside it are metastable sensitivities.
- Vary each phase's nonconfigurational entropy independently at
  \(S_f/R=0,1.5,3\); these are sensitivity values, not estimated
  uncertainties. Retain a separate test at \(A=2\,T\)
  J/mol sites for \(T\) in K, with \(G_f\) and the host fixed.
  Hatcher's harmonic α-Fe entropy cannot be directly transferred to
  δ/γ, and Li/Schneider's partly shared spin models do not determine
  the nonmagnetic term. Keep their magnetic contributions and conditional
  positron occupancies outside the objective. Do not fit a new magnetic
  entropy law in this first matched trial.

## Fitting and source roles

The [thermochemistry crosswalk](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Fe-solid-calorimetry-crosswalk.md)
documents conventions, provenance and open primary sources. Pre-fit only
the occupied Cp slope with the Cp candidate adapter, then jointly fit
the four named host corrections with phase thermochemistry and the same
source weights in all matched arms. Run a vacancy-free host refit, add the
fixed vacancy profiles to that host, and refit the same four coefficients
conditional on each profile. Use the ESPEI fixed-configuration
thermochemistry evaluator on the occupied host and add the exact relaxed
vacancy H/Cp differences where applicable. Use the equality of isolated
phase G at the two selected Benz–Elliott fixed points; the melting
temperature remains out of the objective. The normal ESPEI ZPF solver
does not provide a signed unary phase-crossing residual at these fixed
compositions. Use a deterministic reference and ESPEI's ensemble optimizer
on the same objective.

Also repeat the vacancy-free and central-vacancy fits with the BCC slope
fixed at zero. This tests whether preserving the original occupied BCC
shape and its integrated melting reference removes drift without calibrating
to the held melt point. The FCC slope/intercept/entropy have the same
meaning, bounds, and rows as in the four-coefficient runs.

Train on corrected Rogez α/γ and Cezairliyan–McClure γ/δ Cp; take out
the narrow Curie peak row for comparison because the bulk magnetic shape
is fixed. Allotrope enthalpies from Rogez report α→γ; keep the Braun
α→γ and γ→δ values and selected Orr thermochemistry as comparison.
Use the whole archival Braun γ/δ Cp group as qualified holdout and
reverse the high-T source selection in a separate **sensitivity**, using
the archived Braun γ/δ Cp and withholding all Cezairliyan Cp (both
specimens). Braun has no verified point/pixel map and is not a basis for
promotion. Anderson's measurement-like subset and Orr's evaluated
high-temperature enthalpies are separate comparison groups, with
\(H_{\rm BCC}(298.15)\) as the common zero. No cross-data pressure
correction is made: phase comparisons and the unary phase sequence are
at 1 bar, with no model pressure term over this scope.

## Morris drop-enthalpy refit

With `--include-morris`, add the five δ and fourteen liquid single-phase
Table 2 drops from [RI 6723](https://hdl.handle.net/2027/mdp.39015078525220).
Use the validated JSON values and their printed 298 K α-Fe reference:
\(H_\phi(T)-H_{\rm BCC}(298\,\mathrm K)\), with the observed hot branch
constrained, and vacancies relaxed where modeled. Stock ESPEI's generic DH
interpretation does not supply this shared reference. Use the existing
occupied ESPEI HM evaluator for both nodes and add the relaxed corrections
before differencing. Keep 298.15 K as the host-shape anchor; no pressure,
temperature-scale, or further unit conversion is applied. The nominal source
pressure is 101325 Pa and the model is pressure-independent here.

Use the existing 500 J/mol Fe drop-enthalpy comparison scale and multiply by
\(\sqrt{n_{\rm branch}}/w_{\rm JSON}\) in the fit, so the 14 liquid drops do
not dominate the five δ drops by count alone. Treat neither this scale nor
the paper's branch regression scatter as an experimental uncertainty.
Keep both branches together in whole-acquisition holdouts, using paired
controls under both original high-T Cp splits. The three partially melted
drops have no phase fractions and are excluded. The fitted Table 3 fusion
heat is a dependent cross-check at the adopted 1808 K calibration point,
which is not a temperature target.

The Morris data add constraints on integrated thermochemistry; they do not
motivate adding a Cp or vacancy term. Keep the liquid shape and its Gibbs
reference fixed in this matched trial. The liquid drop residuals are scored,
but have essentially no fit leverage except the tiny model reference
subtraction at 298 K when the BCC slope is free. In the fixed-BCC-shape
arms neither branch can constrain any of the released FCC coefficients.
Compare phase-constrained scores with the predicted stable phase at
each drop, the melt crossing, the fusion enthalpy and the γ→δ latent heat
before interpreting a drop-enthalpy gain.

## Melt-constrained δ and liquid enthalpies

With `--include-morris --constrain-melt`, retain those fixed-liquid controls
and fit additional matched unary arms. Keep the solid equations, bounds and
likelihood rows unchanged. Compare no vacancies, central vacancies
(\(S_f/R=1.5\) in both phases), and central vacancies with the BCC shape fixed.

Add only \(\Delta G_\ell=\Delta H_\ell-T\Delta S_\ell\) to the Fe liquid
endmember. A constant H shift addresses the branch-level enthalpy level
on the common α reference without changing the seed liquid heat capacity.
The entropy shift moves the liquid Gibbs level at the melting point without
changing H. Derive it from
\(\Delta S_\ell=[G_{\ell,0}(T_m)+\Delta H_\ell-G_\delta^{\rm relaxed}(T_m)]/T_m\)
at \(T_m=1809.15\) K, the adopted Benz–Elliott pure-Fe selection (not
measured in their diffusion couples), independent of the Morris drops.
Enforce equality by substitution, with no extra residual or fitted entropy
parameter. Report this temperature as imposed, and check that the
crossing is stable, has positive fusion enthalpy and survives XML reload.
The correction is a local thermochemical calibration for the solid and
near-melt liquid data; it is not a liquid Cp refit, a third-law calibration,
or a check of vaporization or Fe–C phase equilibria.

Fit \(\Delta H_\ell\) in units of 1000 J/mol Fe, with a symmetric ±5000
J/mol Fe search guardrail wide relative to the observed branch bias.
Run bounded linear-loss TRF on the same weighted rows and compare
ESPEI's ensemble result for the central arm in each Morris-included Cp
split. Withhold the complete Morris acquisition in each split and fix
\(\Delta H_\ell=0\) there: the remaining rows do not identify a liquid
enthalpy offset, even though the imposed equality still determines
\(\Delta S_\ell\). Keep the Table 3 Morris fusion reduction and the
Vollmer follow-up fusion and measured liquid Cp plateau as checks only.
The Braun and Vollmer fusion values do not establish separate acquisitions.
Withhold all nine verified Schaefers Table 3 liquid drops as an independent
acquisition. Use the printed common α reference at 298 K with relaxed
vacancies and phase-constrained liquid even for the six undercooled points.
Separate the below/above-melt scores; two above-melt points test extrapolation
beyond the Morris range. The paper's ±5% accuracy is not a set of
independent row errors. No verified second absolute δ drop series enters
the Morris-only trial.

## Ferrier–Olette drop-enthalpy refit

With `--include-morris --constrain-melt --include-ferrier`, add the two
validated 1962 Ferrier–Olette figure records (seven δ and 15 liquid drops).
Evaluate the phase-constrained \(H_\phi(T,P)-H_\alpha(298.15\,\mathrm K,P)\)
in J/mol Fe at the reported apparatus pressure of 2666.45 Pa. The chosen
condensed Gibbs functions have no pressure dependence. Methods A and B
belong to one acquisition; retain their row labels and use one 500 J/mol Fe
base scale per branch with the existing \(\sqrt{n}/w_{\rm JSON}\) rule.
Neither the authors' excluded 1937 °C drop nor the same-source γ→δ and
fusion reductions enter the objective.

Under both existing Cp splits compare both acquisitions fitted, Morris only
(previous objective), and Ferrier–Olette only. Withhold both branches and
both methods together. In either single-acquisition fold the remaining
liquid drops identify \(\Delta H_\ell\). Retain the 1809.15 K equality and
the same liquid \(C_p\), host terms, vacancy assumptions, TRF bounds, and
ESPEI optimizer. Compare the in-sample fit to same-pressure, phase-constrained
holdout errors, the stable fields at the drops, the withheld Schaefers
enthalpies, and the Vollmer fusion reduction. The 1959 solid-run crosswalk
remains unresolved. Separate pressure conventions, digitization and possible
sample contamination limit attribution of source disagreement to the model.

## Desai γ→δ refit

Add `--desai` to the three Ferrier flags for a detached, imposed-melt
comparison. For each of the same six Cp/drop splits, repeat the Ferrier
parent objective, then replace only its Benz–Elliott 1665.15 K A4 anchor
with Desai's IPTS-68 value of 1667 K. Run this temperature-only control
before adding one \(H_\delta-H_\gamma\) row at 1667 K. Use Desai's
850 ± 80 J/mol Fe recommendation for the evaluated case and separately
substitute the 765 ± 22 J/mol Fe Sale–Normanton value quoted by Desai.
These are explicit selections of disabled archival JSON records; both
use the inherited 80 J/mol Fe scale, not inverse reported variance.
The heat and the equality are different observables but partly share
source evidence. Retain the Braun heat at its primary 1664 K and the
legacy version as linked, unscored comparisons. The recommendation also
uses Braun; the train/test split is on Cp and is not a blind Braun
holdout for A4. Do not score the Desai enthalpy jump or entropy separately.
Sale–Normanton's original conditions and reduction are unavailable,
and no original run temperature is inferred from the evaluation.

Use the same host shapes, reference conventions, bounds, defect controls
and fixed liquid Cp as in the Ferrier refit. Compare vacancy-free, fixed
host with imposed central vacancies, released host with central vacancies,
and BCC shape fixed with and without central vacancies. In the fixed-host case keep
the vacancy-free four solid coefficients and liquid enthalpy offset;
rederive liquid entropy to preserve the 1809.15 K melt. Profile the
independent 0/1.5/3 entropy grid in the two combined-drop evaluated
fits; no new formation term or physical estimate is introduced. The
1973 pulse arrests, apparent radiance, derived emittance and R-4 heat
remain contextual evidence. Score the parent coefficients on each changed
objective before interpreting gains. Run TRF before ESPEI in each evaluated
fold and in the two combined-drop quoted-heat folds. Compare complete
source holdouts, stable δ coverage and the fusion discrepancy before
considering any downstream use.
