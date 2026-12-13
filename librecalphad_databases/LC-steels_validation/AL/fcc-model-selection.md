# FCC Al: Einstein model and additional terms

Use a single Einstein oscillator temperature as the effective vibrational
baseline for FCC Al. [Bigdeli et al. (2019), §3 and Tables 1–2](https://doi.org/10.1016/j.calphad.2019.02.008)
provide the starting model family. This selection is for the first detached
comparison on near-ambient **bulk** FCC calorimetry, from the lowest selected
reported temperature through the solid side of melting. The
[source audit](https://github.com/mfrichtl/ESPEI-datasets/blob/f8b2c3e2c2f81d16d25d116a6c6a8e2ec3d3ba8d/source-data/Bigdeli2019-fcc-aluminum.md)
records the published and supplementary equations.

## What Bigdeli uses

The rendered Tables 1 and 2 and the supplementary TDBs use an Einstein
term plus a constant and \(c_2T^2+c_3T^3+c_5T^5\) on their lower branches.
The polynomial contributes \(-2c_2T-6c_3T^2-20c_5T^4\) to \(C_p\).
Section 3's schematic Eq. (1) instead shows a \(T^4\) Gibbs term,
described as an anharmonic correction; it is absent from the tabulated
lower branches. Use the TDB forms when reproducing the benchmarks.

The \(T^2\) Gibbs term is motivated by the Sommerfeld electronic heat
capacity. Treat the higher-order tabulated terms as finite-range
corrections. In particular, the \(T^3\) Gibbs term gives \(T^2\) in
\(C_p\); it cannot represent the \(T^3\) acoustic limit. The paper itself
notes the limits of its single Einstein oscillator below 100 K.

## First candidate comparison

Use these two nested shapes on the same experimental rows:

\[
\begin{aligned}
G_\mathrm{FCC}(T) &=
h_0-Ts_0+\tfrac32 R\theta_E
+3RT\ln[1-\exp(-\theta_E/T)]
-\tfrac12\gamma T^2-\tfrac{1}{20}qT^5,\\
C_p(T) &= 3R\,\frac{x^2\exp(-x)}{[1-\exp(-x)]^2}
+\gamma T+qT^4,\qquad x=\theta_E/T .
\end{aligned}
\]

| Term | Treatment and physical basis |
|---|---|
| Einstein | Fit \(\theta_E>0\) in both cases (K). One effective frequency describes the rise and eventual saturation of the harmonic lattice contribution toward \(3R\); it does not resolve the FCC acoustic spectrum at low temperature. |
| \(\gamma T\) | Fit \(\gamma\ge 0\) in both cases (J/(mol Al·K²)). A normal metal has a leading linear electronic \(C_p\) at low temperature. A single coefficient extended over the fitted range is an approximation; check it against independently verified normal-state evidence before interpreting it as a measured Sommerfeld coefficient. |
| \(qT^4\) | Fix \(q=0\) in the control; allow \(q\ge 0\) in the expanded trial (J/(mol Al·K⁵)). This is the \(T^5\) Gibbs term from both Bigdeli tables, expressed in \(C_p\) units. It is a finite-range representation of positive near-melting excess in their descriptions and in bulk calorimetry. It cannot distinguish anharmonicity, thermal expansion, and vacancies from each other. Retain it only if the high-temperature \(C_p\) residuals and independent enthalpy increments support it. |
| \(h_0-Ts_0\) | \(h_0\) in J/mol Al and \(s_0\) in J/(mol Al·K) are reference offsets. Leave them out of the shape fit because neither changes \(C_p\); determine the FCC reference separately. |

Use \(T\) in K, \(G\) in J/mol Al, and \(R\) in J/(mol Al·K);
record the fitter's actual \(R\) in the run. In the direct fitter this
is the built-in Einstein term plus the symbolic \(C_p\) correction
\(\gamma T+qT^4\).
Select and record the rows before fitting, retain the reported low
temperatures, and compare the two shapes on identical inputs. Score the
Ditmars and McDonald solid enthalpy holdouts separately at their reported
reference temperatures.

Plot and inspect low-temperature residuals separately. If the Einstein
shape misses the acoustic rise, review a lattice contribution that
recovers \(T^3\) while keeping the total lattice mode weight consistent
with \(3R\). Adding a second full lattice term would double count the
harmonic contribution. Neither the Bigdeli \(T^3\) Gibbs term nor the
selected high-temperature correction addresses this limit. The trial
equations are finite-range comparisons and are not a zero-temperature
or superconducting description. Native `THETA` represents the single
Einstein oscillator; a different lattice term needs an explicit Gibbs
export and XML parity check before it can replace that representation.

## Weighted acoustic–Einstein trial

For the detached follow-up, redistribute the lattice weight between an
acoustic contribution and an effective Einstein oscillator:

\[
\begin{aligned}
C_p(T) &= 3R\left[w\frac{T^3}{(T^2+\theta_A^2)^{3/2}}
                 +(1-w)\frac{x^2e^{-x}}{(1-e^{-x})^2}\right]
                  +\gamma T+qT^4,\qquad x=\theta_E/T,\\
H(T)-H(0) &= 3R\left[w\frac{(s-\theta_A)^2}{s}
                 +(1-w)\frac{\theta_E}{e^x-1}\right]
                 +\frac{\gamma T^2}{2}+\frac{qT^5}{5},
                 \qquad s=\sqrt{T^2+\theta_A^2}.
\end{aligned}
\]

The measured cold-end rise, which the first Einstein fit underpredicts
around 20 K, motivates an explicit acoustic term. Long-wavelength acoustic
phonons give a leading lattice \(T^3\) contribution in a three-dimensional
solid. The kernel used in the [diamond trial](../C/C-fit-diamond.py) has that
limit, with coefficient \(3Rw/\theta_A^3\), and tends to one at high
temperature. It is a smooth crossover approximation rather than an Al phonon
density of states or a Debye integral. \(\theta_A\) is its crossover scale in K;
\(w\) is a fitted effective weight, not a count of acoustic or optical branches.
The Einstein term represents the remaining lattice response at higher
frequencies, not a separate optical branch of monatomic FCC Al. The weights
sum to one so the **lattice** contribution tends to \(3R\).

Refit both temperatures, \(w\), and the electronic and near-melting
coefficients together so the extra cold-end heat capacity does not simply
add to the previous overprediction around 80 K. Use the same finite-range
interpretation and units for \(\gamma\) and \(q\) as above. Use \(T\) in K,
\(H\) in J/mol Al, and hold \(R=8.3145\) J/(mol Al·K) fixed. Exploratory
bounds are \(10\le\theta_A\le1000\) K, \(100\le\theta_E\le1000\) K,
\(0\le w\le1\), \(\gamma\ge0\), and \(q\ge0\). These bounds specify the
numerical search, not independent measurements.

Fit only the same 337 reported FCC observations from 7.152 to 933.25 K.
Minimize the sum of squared fractional \(C_p\) residuals with equal point
weights and no synthetic targets; report its square root as the relative
residual norm. Compare against both unchanged parent shapes, both fixed
Bigdeli curves at 1 bar, and the Ditmars and McDonald enthalpy increments at
their separate FCC reference temperatures. The analytic enthalpy above
defines increments only; no absolute \(H/S\) reference or Gibbs export is
selected in this trial.

## Thermal-expansion correction: supported range

Test thermal dilation as a replacement for \(qT^4\). In this trial the
weighted acoustic–Einstein lattice term and \(\gamma T\) from the preceding
equation would approximate \(C_v(T)\) along the near-ambient FCC path,
with \(q=0\). Thermal dilation is the additional heat capacity of expansion
at constant pressure. It does not describe intrinsic anharmonicity at
fixed volume or assign the remaining excess to vacancies. The preceding
acoustic coefficients came from a \(C_p\) fit; treating them as fixed
\(C_v\) coefficients would only be a sensitivity check.

Use the [printed Gerlich–Fisher Table 2 \(B_S\) record](https://github.com/mfrichtl/ESPEI-datasets/blob/2df412218920903773c2786b14a66edd62382796/datasets/1-unary/Al/elasticity/AL-BULK_MODULUS_ADIABATIC-FCC_A1-GerlichFisher1969-table-2.json)
once, together with the [Lu atmospheric `V0`/`VA` pair](https://github.com/mfrichtl/ESPEI-datasets/blob/2df412218920903773c2786b14a66edd62382796/datasets/1-unary/Al/volume/AL-VOLUME_MODEL_V0-FCC_A1-Lu2005-atmospheric-table-1.json)
and its [volume and expansivity equations](README.md#fcc-molar-volume-and-expansivity).
The ultrasonic \(B_S\) is adiabatic. Its numeric measurement pressure
is unreported; combining it with the 101325 Pa Lu assessment assumes
both describe the same near-ambient solid without a pressure correction.
The ultrasonic reduction itself includes a Touloukian expansion input;
overlap with the later expansion compilation used by Lu is unverified.
Lu's adopted expansivity is for bulk FCC Al, with no vacancy subtraction
here. The combination assumes a common thermoelastic response; it does
not establish whether any near-melt relaxations are sampled equivalently
by ultrasound and calorimetry.

For hydrostatic response at the same state,

\[
D_S=T V_m B_S\alpha_V^2,\qquad
C_p-C_v=T V_m B_T\alpha_V^2,\qquad
\frac{B_T}{B_S}=\frac{C_v}{C_p}.
\]

Use \(T\) in K, \(V_m\) in \(\mathrm{m^3/mol\,Al}\), the volumetric
\(\alpha_V=(\partial\ln V_m/\partial T)_P\) in \(\mathrm{K^{-1}}\),
moduli in Pa, and \(D_S,C_p,C_v\) in \(\mathrm{J/(mol\,Al\,K)}\).
For a **data-derived diagnostic**, supplying an observed \(C_p\) gives
\(B_T=B_S C_p/(C_p+D_S)\) and \(C_p-C_v=D_S C_p/(C_p+D_S)\).
The result shares that calorimetry and cannot be used as an independent
correction when scoring those same \(C_p\) observations.

For **prediction**, supply a positive modeled \(C_v\) instead. The positive
root of \(C_p^2-C_vC_p-D_SC_v=0\) gives

\[
C_p=\frac{C_v}{2}\left(1+\sqrt{1+4D_S/C_v}\right),\qquad
C_p-C_v=\frac{2D_S}{1+\sqrt{1+4D_S/C_v}},\qquad
B_T=B_S C_v/C_p.
\]

The input scale \(D_S\) gives an upper bound on the positive correction.
At the printed temperatures below, it was evaluated from the two linked
records without calorimetric input or parameter optimization:

| \(T\) (K) | Printed \(B_S\) (GPa) | \(D_S\) (J/(mol Al·K)) |
|---:|---:|---:|
| 300 | 75.71 | 1.078 |
| 500 | 72.01 | 2.317 |
| 600 | 69.91 | 3.137 |
| 900 | 62.88 | 6.956 |
| 925 | 62.23 | 7.393 |

The original Lu and Gerlich–Fisher overlap is **298.15–925 K**, using
interpolation between bracketing \(B_S\) tabulations for off-grid evaluations. A scoped
diagnostic can use linear interpolation of the as-printed \(B_S\), with
no extrapolation. The overlap includes **107 of the 337** existing
\(C_p\) observations. The other 229 are below the reviewed Lu range,
and the solid Schmidt value at 933.25 K is above Table 2. Extending Lu's
inverse-temperature term into the cryogenic range would not give a
physical expansivity. Holding or extrapolating \(B_S\) from the last
elastic row through melting would likewise be a separate assumption.

An enthalpy comparison requires \(\int_{T_\mathrm{ref}}^T C_p(u,P)\,du\) to
be supported over the entire interval. The near-ambient McDonald FCC
comparison is covered from its 298.15 K reference. The Ditmars drops
begin above 298.15 K but all use 273.15 K as their zero, so the full
increment needs the cold-end extension below. Keep both Bigdeli
benchmarks and the Ditmars and McDonald increments at their original
references outside the objective.

### Low-temperature modulus evidence

The [Kamm–Alers Table I \(B_S\) record](https://github.com/mfrichtl/ESPEI-datasets/blob/b8bf724908d799d9e7d392147a8dcc0ac522e4ba/datasets/1-unary/Al/elasticity/AL-BULK_MODULUS_ADIABATIC-FCC_A1-KammAlers1964-table-I.json)
provides the cold-end modulus from 4.2–300 K ultrasonic experiments.
The table samples the authors' smoothed curves every 20 K, with a
separately labeled extrapolated 0 K value. Evaluations below its first
in-range table row at 20 K would depend on the interpolation and treatment
of that extrapolated anchor. The two studies overlap at 293–300 K;
at 300 K their reported values are **76.08 GPa** (Kamm–Alers) and
**75.71 GPa** (Gerlich–Fisher), a **0.37 GPa** difference. Review how to
join the series before using them as a continuous input.

Kamm–Alers used Corruccini–Gniewek for its sample-length corrections,
so that expansion compilation would be a shared input. Kroeger–Swenson
provides separate absolute dilatometry.

### Cold-end expansivity and volume

Use the validated [Al Table III \(\alpha_L\) record](https://github.com/mfrichtl/ESPEI-datasets/blob/487b612ea033997dc2334f7512b119d66064130b/datasets/1-unary/Al/volume/AL-ALPHA_LINEAR-FCC_A1-KroegerSwenson1977-table-III.json).
These are author-smoothed values at 2–320 K. They are quoted at the
source temperatures under vacuum. Combining them with Lu and the
ultrasonic tables assumes a common near-ambient path without a pressure
or temperature-scale adjustment. The [source audit](https://github.com/mfrichtl/ESPEI-datasets/blob/487b612ea033997dc2334f7512b119d66064130b/source-data/KroegerSwenson1977-expansion.md#reproducing-table-iii-from-table-ii)
documents why the as-printed 2–32 K polynomial is held. Table III length
ratios share the same expansion and are dependent checks.

Let \(a_{\rm KS}(T)\) be the shape-preserving cubic interpolant (PCHIP)
of that record, with no extrapolation, and \(a_{\rm Lu}(T)=A'(T)/3\)
from the Lu atmospheric `VA` exponent \(A\). On the overlap:

| \(T\) (K) | \(a_{\rm KS}\) (\(10^{-6}\,\mathrm{K^{-1}}\)) | \(a_{\rm Lu}\) (\(10^{-6}\,\mathrm{K^{-1}}\)) | KS relative to Lu |
|---:|---:|---:|---:|
| 298.15 | 22.9827 | 22.9324 | +0.22% |
| 300 | 23.0240 | 22.9694 | +0.24% |
| 310 | 23.2463 | 23.1656 | +0.35% |
| 320 | 23.4660 | 23.3561 | +0.47% |

For the input sensitivity, use \(w=3x^2-2x^3\) with
\(x=(T-T_{\rm lo})/(T_{\rm hi}-T_{\rm lo})\) inside each overlap.
For expansion take \((T_{\rm lo},T_{\rm hi})=(298.15,320)\,\mathrm K\);
use \(\alpha_V=3[(1-w)a_{\rm KS}+w a_{\rm Lu}]\) inside, \(3a_{\rm KS}\)
below, and \(3a_{\rm Lu}\) above. This gives a continuous cubic-crystal
expansivity and matches the component slopes at the overlap endpoints.
Integrate the **joined** derivative to give

\[
V_m(T)=V_{\rm Lu}(320\,\mathrm K)\exp\!\left(
  \int_{320\,\mathrm K}^{T}\alpha_V(u)\,du\right),\qquad T<320\,\mathrm K,
\]

and use \(V_{\rm Lu}(T)=V_0e^{A(T)}\) above. The declared anchor is
**10.011147 cm³/mol Al** at 320 K and 101325 Pa, preserving the Lu
volume above the blend. The result gives **9.995947 cm³/mol** at 298.15 K
(2.2 ppm below Lu), **9.978948** at 273.15 K, and **9.868912** at 7.152 K.
Using the 293.15 K normalization and the printed 273.15 K length ratio
reproduces the 273.15 K volume to about 1.1 ppm as a dependent check. Numerical
derivatives of \(\ln V_m\) agree with the supplied \(\alpha_V\) at both
blend endpoints and the temperature probes below.

### Dilation input sensitivity over the selected rows

Interpolate the corrected Kamm–Alers and printed Gerlich–Fisher
\(B_S\) tables linearly. Join them as \((1-w)B_{S,\rm KA}+w B_{S,\rm GF}\)
over **293–300 K** using the same \(w\) with these endpoints. This avoids
a discrete step in the input without recalibrating either series.
Use only Kamm–Alers below the blend and only Gerlich–Fisher above. Below
20 K, compare interpolation to the labeled 0 K extrapolated anchor
against holding the 20 K value. Use neither as new measured evidence.

| \(T\) (K) | Joined \(B_S\) (GPa) | Dilation upper bound \(D_S\) (J/(mol Al·K)) |
|---:|---:|---:|
| 7.152 | 79.37285 | \(1.65\times10^{-8}\) |
| 15 | 79.365 | \(1.10\times10^{-6}\) |
| 20 | 79.360 | \(7.48\times10^{-6}\) |
| 60 | 79.310 | 0.0128 |
| 100 | 79.010 | 0.1039 |
| 273.15 | 76.523 | 0.9415 |
| 298.15 | 75.790 | 1.0738 |
| 925 | 62.230 | 7.3933 |

Holding the 20 K modulus changes \(D_S\) at 7.152 K by about
\(3\times10^{-12}\,\mathrm{J/(mol\,Al\,K)}\). Kroeger–Swenson report
specimen/anneal sensitivity below about 15 K. Even a 5% perturbation of
\(\alpha_V\) changes \(D_S\) by only about 10% at fixed \(V_m,B_S\);
the correction there is already less than \(1.1\times10^{-6}\)
\(\mathrm{J/(mol\,Al\,K)}\) in this interpolation. Treat this as scale
sensitivity, not an uncertainty interval. Collins–White–Swenson is a
separate comparison for the affected seven \(C_p\) rows; its original
tables remain unavailable.

For the **925–933.25 K** gap, continuing the last tabulated modulus
slope gives \(B_S=62.23\,\mathrm{GPa}-(0.026\,\mathrm{GPa/K})(T-925\,\mathrm K)\).
The 875–925 K
secant gives \(-0.0264\,\mathrm{GPa/K}\). Both trends yield
\(D_S\approx7.542\,\mathrm{J/(mol\,Al\,K)}\) at 933.25 K. Holding
62.23 GPa instead gives **7.569 J/(mol Al·K)**, a difference under
0.027 J/(mol Al·K). At fixed positive \(C_v\), the change in the actual
positive-root \(C_p\) is no larger than the change in \(D_S\).
These short continuations quantify sensitivity to the last Gerlich–Fisher
slope; they do not bound a distinct softening mechanism close to melting.
[Tallon–Wolfenden](https://doi.org/10.1016/0022-3697%2879%2990037-4)
is a discrepant experimental comparison that ends below the gap;
[Raju et al.](https://doi.org/10.1016/S0038-1098%2801%2900517-8)
evaluates the high-temperature modulus using thermal properties and is
therefore a source guide rather than an independent holdout.

The 337 rows in the matched acoustic comparison were checked against
the validated `CPM` records with source labels and repetitions intact.
**324** rows lie within the non-extrapolated modulus range (20–925 K).
That range also covers the entire integration interval for every
Ditmars and McDonald FCC drop at its original reference. **12** \(C_p\)
rows below 20 K use the cold anchor treatment; only the solid Schmidt
row at 933.25 K uses a hot continuation. These inputs allow a detached
full-range sensitivity for the dilation replacement. No \(C_p\)
optimization, holdout scoring, or assessed parameter change was made.

## Vacancy and continuation scope

Keep explicit database vacancies deferred. The selected observations are bulk
calorimetry; apply no calculated vacancy subtraction to observations. Compare with both
Bigdeli references at 1 bar outside the objective: Table 2 is the primary
vacancy-subtracted comparison, and Table 1 is the companion fit to bulk
calorimetry. Their difference cannot be used as a vacancy measurement,
since the Einstein temperatures and polynomial coefficients also differ.

The \(T\ln(T/1\,\mathrm K)\), \(T^{-5}\), and \(T^{-11}\) terms describe
Bigdeli's separate high-temperature continuations. Keep them in the
[benchmark](README.md#required-bigdeli-fcc-benchmark). Select any new
metastable FCC continuation separately after reviewing the stable-range
shape; neither the 1200 K simulation-based breakpoint nor a liquid
\(C_p\) target constrains this FCC fit.

Leave the Chen–Sundman-style `melt` term used in the Fe fitting workflow
out of the first joint Al Gibbs fit. It is a modeling convenience for
continuing a solid branch above melting. If the Al assessment later
needs that continuation, review it separately from the physical
FCC–liquid Gibbs crossing and the measured heat of fusion.

### Detached equilibrium-monovacancy sensitivity

The formation of equilibrium monovacancies absorbs enthalpy as their
population grows. Test a near-ambient dilute contribution with
the [Khellaf–Seeger–Emrick Al quench/dilatometry pair](https://doi.org/10.2320/matertrans.43.186)
(Eqs. 4 and 7, §4.1, and the monovacancy limit of Eq. B·14). With
\(g_f=h_f-Ts_f\) per mole of vacancies, the first-order dilute increments
per mole of Al are
\[
x_v=e^{-g_f/(RT)},\qquad
\Delta G_v=-RTx_v,\qquad
\Delta H_v=h_fx_v,\qquad
\Delta C_{p,v}=h_f\,dx_v/dT=\frac{x_vh_f^2}{RT^2}.
\]
The fixed enthalpy is 0.65 eV/defect (converted to J/mol vacancies);
\(s_f/R=0.76\) from the same reduction. The entropy inherits
Simmons–Balluffi and other dilatometry, but neither coefficient
is calibrated to the calorimetry being reviewed. The population term
tends exponentially to zero on cooling. Treat its extension beyond
the quench range as a sensitivity: divacancies, interactions, and
temperature-dependent formation enthalpy/entropy can change the rise.
Compare [Grabowski et al., Eq. (31)](https://doi.org/10.1103/PhysRevB.79.134106)
and [Glensk et al., Table I](https://doi.org/10.1103/PhysRevX.4.011018).

Lu's §4 Al discussion (p. 73) explicitly neglects small differences
between macroscopic and lattice expansion. Fig. 3(c) includes
Simmons–Balluffi; no fit weights or separate vacancy expansivity are
reported. The assessed \(V_m,\alpha_V\) can therefore already contain
part of the vacancy expansion. Compare two all-fixed assumptions:

1. Add \(\Delta C_{p,v}\) to the parent with the inputs unchanged.
2. Before adding the same isobaric increment, remove an assumed full
   monovacancy volume contribution from the dilation calculation:
   \(V_{\rm host}=V_m/(1+\eta x_v)\) and
   \(\alpha_{\rm host}=\alpha_V-\eta x'_v/(1+\eta x_v)\), using
   the constant \(V_f/V_A=\eta=0.62\) quoted by Khellaf §4.6 from
   Emrick–McArdle. Evaluate the parent dilation equation with
   \(D_{S,\rm host}=T V_{\rm host}B_S\alpha_{\rm host}^2\).

The second case is an overlap check: assuming the full modeled volume
effect is present, holding \(B_S\) fixed, and using a constant formation
volume ratio beyond its pressure-quench reference are approximations.
These cases do not bound a statistical or physical uncertainty interval.
The parent \(C_v\) was fitted to bulk calorimetry and may itself absorb
some vacancy response. Neither case identifies a vacancy-free \(C_v\) or
determines a pressure-dependent Gibbs model.

Use the exact 337 parent temperatures and observations and the
original Ditmars and McDonald enthalpy references. For each new
\(C_p\) curve integrate relative to each source zero. No optimization
or adjustment to the calorimetry is performed. Keep Bigdeli Table 2
and Table 1 fixed at 1 bar and save their unshifted branch checks.

### Frozen-dilation quartic sensitivity

Use the quartic \(C_p\) term from the [first candidate comparison](#first-candidate-comparison)
as an effective residual solid-side correction to the detached dilation model:

$$
C_{p,q}(T)=C_{p,0}(T)+q_*\bigl(T/T_*\bigr)^4,\qquad T_*=933.25\ \mathrm K.
$$

Here \(q_*\geq0\), in J/(mol Al·K), is the additional heat capacity at
the parent coverage limit, not a liquid anchor. The \(T^5\) Gibbs term in
both Bigdeli supplements motivates the shape. It is a finite-range
representation of excess heat capacity beyond the fitted harmonic,
electronic and thermoelastic terms. Bulk calorimetry does not isolate
intrinsic anharmonicity from other excess contributions, and neither
monovacancies nor partial melting are identified by this parameter.

Freeze the parent acoustic–Einstein coefficients, electronic coefficient,
and thermoelastic inputs. Fit only \(q_*\) to the original 337 FCC rows
with equal weights on fractional residuals. Quantify remaining changes
below 100 K. Also evaluate an all-fixed case that closes the parent
Schmidt \(C_p\) residual at \(T_*\), to test what it would cost to match
that one point. It is an endpoint diagnostic, not a second optimized
fit. Extend the complete last solid \(C_p\) by the same 0.223 K as the
detached Gibbs parent, and integrate the correction relative to that
parent's FCC reference at 298.15 K.

The proposed change must improve whole-source Ditmars enthalpy increments
without increasing the absolute Schmidt fusion error relative to the
parent. Preserve the distinct McDonald reference, and keep Kramer–Nölting
and both Pochapsky marker families outside the objective. Compare the
same-temperature liquid–FCC enthalpy at the reported 933.25 K, with the
published-gap liquid Gibbs parameters and offsets fixed. Report the
Gibbs crossing residual at the ITS-90 temperature separately, without
recalibrating the liquid. Keep the primary Bigdeli Table 2 benchmark and
bulk Table 1 companion at 1 bar outside the objective.
