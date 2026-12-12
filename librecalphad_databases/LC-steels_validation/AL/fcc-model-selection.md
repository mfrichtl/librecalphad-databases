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

## Vacancy and continuation scope

Keep explicit vacancies deferred. The selected observations are bulk
calorimetry; apply no calculated vacancy subtraction. Compare with both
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
