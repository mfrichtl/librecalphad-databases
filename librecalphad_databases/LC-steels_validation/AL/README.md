# Unary aluminum assessment setup

Assess ambient-pressure `FCC_A1` and `LIQUID` for pure Al and a separate
[neutral monatomic `GAS` endmember](#neutral-monatomic-gas). The first
condensed-phase fit uses primary calorimetry on both sides of melting.
Use FCC Al as the standard element reference at 298.15 K. Metastable
BCC/HCP lattice stabilities, explicit vacancies, and pressure-dependent
condensed-phase volumes are separate scopes.

## Repository audit

[`ESPEI-datasets/datasets/1-unary/Al/`](https://github.com/mfrichtl/ESPEI-datasets/tree/master/datasets/1-unary/Al)
at `c658049` contains **42 records: 0 enabled, 42 when disabled records
are included** through the ESPEI loader.

| Records | Use in the initial assessment |
|---|---|
| 29 Wagman (1968), Table 29(1), p. 207 | Five records for crystalline Al (row 1), including evaluated \(C_p\), \(H(298.15)-H(0)\), and \(S(298.15)\). These provide reference context only; a standard formation zero does not constrain a Gibbs fit. The remaining records describe gas species (including Al₂ and ions) or aqueous Al³⁺, on source-specific phase placeholders. No liquid calorimetry. |
| 7 evaluated FCC records | Five Stott–West positron/structure records and two Kraftmakher vacancy evaluations. Use for a later vacancy-source crosswalk. They provide neither a bulk \(C_p(T)\) series nor an independently constrained explicit vacancy model. |
| 6 Lu et al. (2005) FCC volume records | One series of five Cornish–Burke `VM` points replotted by Lu, two handbook expansivity series, two printed expansion series, and one assessed `V0`/expansivity parameter set. All comparison-only; Fig. 3(c)'s ordinate still needs review. No liquid-volume observations are archived here. |

The [Wagman phase review](https://github.com/mfrichtl/ESPEI-datasets/blob/4a31d4711a3a9455d7f69097f2d3db70ec0eb01f/source-data/Wagman1968.md#crystalline-aluminum)
maps the five records from the elemental `c` row to stable `FCC_A1`
(`AL:VA` on 1:1 sites) at nominal ambient pressure. All five remain
disabled for fitting. The `DH` increment uses FCC Al at **0 K** as its
reference; the paper's `c` denotes a crystalline state and does not
identify a single-crystal specimen.

The [Downie–Martin ingestion](https://github.com/mfrichtl/ESPEI-datasets/blob/1adfa27c347dae435ac877b8d6ddd6ecd8a78d27/source-data/DownieMartin1980-low-temperature-calorimetry.md)
brings the inventory to **48 records: one enabled series and 47 disabled
records**. The [enabled Table 1 series](https://github.com/mfrichtl/ESPEI-datasets/blob/1adfa27c347dae435ac877b8d6ddd6ecd8a78d27/datasets/1-unary/Al/non-equilibrium-thermochemical/FCC_A1/CPM/AL-CPM-FCC_A1-DownieMartin1980-table-1.json)
contains 68 corrected FCC \(C_p\) points from 7.152 to 294.155 K on IPTS-68,
in J/(mol Al·K). The cell was sealed under about 4 kPa He; 101325 Pa in
the record is nominal. Table 2 and the low-temperature regression share
these measurements. At 298.15 K the paper's table prints \(S^\circ=28.24\)
and the discussion gives \(28.4\pm0.1\) J/(mol Al·K); both remain disabled.

The [Takahashi–Azumi–Sekine ingestion](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Takahashi1989-aluminum-calorimetry.md)
brings the inventory to **54 records: six enabled series and 48 disabled
records**. Table 1 adds 189 FCC laser-flash `CPM` observations from 81.49
to 874.04 K. Preserve all five series and repeated measurements under one
specimen/calibration lineage. Table 2's 18 smoothed values are disabled;
Eq. (1) and the Fig. 1 replot share Table 1. Together with Downie–Martin's
adiabatic series this gives 257 primary FCC observations.

The [Bigdeli et al. (2019) ingestion](https://github.com/mfrichtl/ESPEI-datasets/blob/f8b2c3e2c2f81d16d25d116a6c6a8e2ec3d3ba8d/source-data/Bigdeli2019-fcc-aluminum.md)
adds two disabled FCC comparison records (56 total; six enabled, 50
disabled). Both contain published Gibbs functions and full supplementary
coefficients. They add no calorimetric observations.

The [Schmidt–Vollmer–Kohlhaas ingestion](https://github.com/mfrichtl/ESPEI-datasets/blob/e04f57e2cd6e3ef0cb5f76d17eac1c3e641bdafe/source-data/Schmidt1970-aluminum-tungsten-calorimetry.md)
brings the Al inventory to **69 records: eight enabled and 61 disabled**.
Table 2 adds 14 FCC \(C_p\) values (300–933.25 K) and 17 liquid \(C_p\)
values (933.25–1300 K). Preserve both Al branches at 933.25 K and both
liquid entries at 1225 K. The pressure and temperature scale are
unreported; 101325 Pa is nominal and no temperature conversion was
applied. The FCC input now totals 271 values from 7.152 to 933.25 K,
including 164 below 298.15 K; both Bigdeli comparisons cover all 271.
Table 1's measured fusion heat, \(10{,}700\pm100\) J/mol Al, is archived
as a disabled reaction record for explicit fusion review. Its heat
appears again in the Table 2 integrated \(H/S\), which share the measured
\(C_p\) and use solid Al at 300 K as the reference.

The [McDonald ingestion](https://github.com/mfrichtl/ESPEI-datasets/blob/956beb7c5d175b3fd001646446d01d01906ce047/source-data/McDonald1967-aluminum-drop-calorimetry.md)
brings Al to **76 records: ten enabled and 66 disabled**. Table III adds
16 FCC drops (365.8–920.8 K) and 10 liquid drops (941.4–1647.2 K), all
relative to FCC Al at 298.15 K. ESPEI's dataset loader retains both
enabled `DH` records and their reference phase and temperature metadata.
The phase-constrained comparison must use that reference for both
branches; the stock ESPEI fixed-configuration likelihood does not score
`DH`. Keep the BN and TiB₂
crucible assignments, the flagged last BN drop at 727.5 K, and the
nominal pressure visible in reviews. The 933 K marker has no observed
enthalpy. The liquid slope, smoothed curves, and extrapolated fusion gap
from the same drops do not add independent observations. The empty
TiB₂ crucible has separate specimen records under B–Ti.

The [Leitner ingestion](https://github.com/mfrichtl/ESPEI-datasets/blob/e6a55cb4a7e0095cc2a9993d5365b78393b710cc/source-data/Leitner2017-liquid-aluminum.md)
brings Al to **83 records: 11 enabled and 72 disabled**. Fig. 3 supplies
19 unobscured liquid `DH` markers (1102.0–1439.8 K) at 230000 Pa, with
room-temperature FCC Al as the original zero. The exact starting
temperature is unreported; 298.15 K is nominal for comparison. All
Leitner records are held out of the thermochemistry fit. The 86
additional liquid circles whose centers are crossed by the fitted line
are disabled for explicit sensitivity review; the published fusion
gap and liquid slope reuse the same trace. Fig. 1 adds 224 density-to-`VM`
conversions in three disabled volume-comparison records, retaining
230000 Pa for pulse heating and 85000 Pa for electromagnetic levitation.

The [Giauque–Meads ingestion](https://github.com/mfrichtl/ESPEI-datasets/blob/6799dae6fc0fbba0319f6691d4b7a49f8214a682/source-data/GiauqueMeads1941-low-temperature-calorimetry.md)
brings Al to **90 records: 12 enabled and 78 disabled**. Table I adds
66 single-crystal FCC `CPM` observations at 15.29–301.60 K on the
authors' scale (0 °C = 273.10 K). These are reported average
temperatures; the heating-interval endpoints are unavailable.
Direct-fit preparation retains all **337 eligible FCC observations** from
the four primary sources, including **229 below 298.15 K**. This is the
available pool for source selection. The six disabled Table III records
reuse Table I, with the FCC `DH` increment referenced to 0 K.
NBS Report 6484 confirms that its evaluation uses Giauque–Meads and
Kok–Keesom. Wagman's exact input lineage remains unresolved.

The [Ditmars–Plint–Shukla ingestion](https://github.com/mfrichtl/ESPEI-datasets/blob/675bcef46e667a08191fdbae1d1d5e95e72ea6ca/source-data/DitmarsPlintShukla1985-aluminum-drop-calorimetry.md)
brings Al to **100 records: 13 enabled and 87 disabled**. Table II adds
25 author-retained FCC `DH` increments from 323.564 to 922.89 K on
IPTS-68, relative to FCC Al at **273.15 K**. Keep the entire retained
series outside the direct \(C_p\) objective. Three author outliers and
five reacted-capsule runs are archived separately and excluded from the
default score; the reacted runs give no fusion or liquid constraint.
Table AI is a dependent evaluation with a **0 K** enthalpy reference.
The audit traces the silica and Pt–Rh blanks and documents discrepancies
in the printed equations. The published net Al drops are retained.

The [neutral Al gas source archive](https://github.com/mfrichtl/ESPEI-datasets/blob/710604a3032d1633a612e955acb1a6e1a234471f/source-data/Al-gas-spectroscopy-and-thermochemistry.md)
adds 16 disabled records, bringing Al to **116 records: 13 enabled and
103 disabled**. The additions preserve alternative Al I level inputs,
1-bar CODATA gas and FCC references, and evaluated JANAF gas properties
and liquid–gas coexistence.

The [He et al. liquid source audit](https://github.com/mfrichtl/ESPEI-datasets/blob/878113705f0e55581b4af78c9b60359b6f32e68e/source-data/He2021-liquid-aluminum.md)
adds the disabled pure-Al Table 4 model, for **117 records: 13 enabled
and 104 disabled**.

The [Gerlich–Fisher source audit](https://github.com/mfrichtl/ESPEI-datasets/blob/2df412218920903773c2786b14a66edd62382796/source-data/GerlichFisher1969-aluminum-elasticity.md)
adds four disabled elastic records, for **121 records: 13 enabled and
108 disabled**. The 27 Table 2 rows cover 293–925 K. The printed adiabatic
bulk modulus is a dependent reduction of the same ultrasonic stiffnesses.

The [Kamm–Alers source audit](https://github.com/mfrichtl/ESPEI-datasets/blob/b8bf724908d799d9e7d392147a8dcc0ac522e4ba/source-data/KammAlers1964-aluminum-elasticity.md)
adds five disabled elastic records, for **126 records: 13 enabled and
113 disabled**. Table I gives low-temperature reductions through 300 K,
with an extrapolated 0 K row. The source audit preserves the original
printing and explains the arithmetic corrections at 40 and 180 K.

The [Kroeger–Swenson source audit](https://github.com/mfrichtl/ESPEI-datasets/blob/487b612ea033997dc2334f7512b119d66064130b/source-data/KroegerSwenson1977-expansion.md)
adds three disabled Al expansion records, for **129 records: 13 enabled
and 116 disabled**, plus three analogous Cu records. Use the Al Table III
expansivities for the [cold-end dilation input review](fcc-model-selection.md#cold-end-expansivity-and-volume);
the printed first Al polynomial does not reproduce that table.

The [live LC-steels XML](../../LC-steels-thermo.xml), generation seeds,
validation catalog, and companion `LCRefstates.json`/`LCSERparams.json`
have no Al reference. The live FCC phase has `FE,VA:C,VA` on 1:1 sites;
the SUBG liquid contains C and Fe on the first constituent array and
spectator `VA` on the second. Later transfer will need explicit ordered
Al endmember mappings, an agreed SER convention, and a checked SUBG
pure-endpoint normalization. Fit detached from these interfaces.

## Primary sources and remaining gaps

| Priority | Source | Use and independence check |
|---|---|---|
| 1 — direct FCC \(C_p\) | Downie–Martin (1980), adiabatic; [Giauque–Meads (1941)](https://doi.org/10.1021/ja01852a027), single-crystal calorimetry; [Takahashi–Azumi–Sekine (1989)](https://doi.org/10.1016/0040-6031(89)87016-9), laser flash; [Schmidt–Vollmer–Kohlhaas (1970)](https://doi.org/10.1515/zna-1970-8-914), continuous quasi-adiabatic | Compare over shared temperature coverage, retaining the four source lineages and the original temperature scales. Schmidt reaches the solid-side melting limit. |
| 1 — solid enthalpy check | McDonald Table III; Ditmars–Plint–Shukla Table II | Check the direct \(C_p\) fit against two independent whole-source holdouts. Evaluate \(H_\mathrm{FCC}(T,P)-H_\mathrm{FCC}(T_\mathrm{ref},P)\) at each source's reported temperatures, with \(T_\mathrm{ref}=298.15\) K for McDonald and \(273.15\) K for Ditmars. Keep both observations and metrics separate; a same-reference reader needs one selection per zero. |
| 1 — liquid and fusion | McDonald Table III; Schmidt–Vollmer–Kohlhaas (1970), Tables 1–2 | Fit the [two-state liquid model](#liquid-model-selection) using McDonald's liquid increments referenced to FCC Al at 298.15 K and Schmidt's measured fusion heat. Compare independently against Schmidt's reported liquid \(C_p\). McDonald's extrapolated 933 K gap shares the drops; Schmidt's integrated enthalpies share its \(C_p\) and fusion value. |
| 2 — modern liquid holdout | [Leitner et al. (2017)](https://doi.org/10.1007/s11661-017-4053-6) and [erratum](https://doi.org/10.1007/s11661-017-4091-0) | Check the unobscured Fig. 3 `DH` markers against \(H_\mathrm{LIQUID}(T,P)-H_\mathrm{FCC}(T_\mathrm{room},P)\) at 2.3 bar. Only one unobscured marker is above 1165 K; show that coverage limit when judging curvature. The melting plateau calibrates the pyrometer and does not independently determine \(T_m\). |
| 2 — low-temperature physics | [Phillips (1959)](https://doi.org/10.1103/PhysRev.114.676) and [Kok–Keesom (1937)](https://doi.org/10.1016/S0031-8914%2837%2980153-6) | Recover the original low-temperature rows and separate normal and superconducting branches. Trace reuse in evaluated comparisons and distinguish derived coefficients from independent observations. |

The [Al source checklist](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/future-sources/Al.md)
tracks access, source lineage, and secondary leads. The [Gabriel et al.
workbook](https://doi.org/10.18126/to2p-lmot) is a useful crosswalk for
McDonald, Downie–Martin and Schmidt. Check each series against the
original pages; their rescaled uncertainties and molecular simulations are
not extra measurements. The workbook listing routes downloads through
Globus; the file has not been recovered. Marchidan–Ciopec is deferred as
an additional holdout. The first candidate review can use the verified
McDonald and Ditmars FCC drops with their separate reference temperatures.
The [Brooks–Stansbury crosswalk](https://github.com/mfrichtl/ESPEI-datasets/blob/675bcef46e667a08191fdbae1d1d5e95e72ea6ca/source-data/BrooksStansbury1974-calorimetry-crosswalk.md)
identifies the seven Fig. 1 source curves and separates the alumina
checks; it supplies no additional \(C_p\) observations.
The apparatus references for Schmidt and McDonald are identified;
thermometry and calibration details still need verification.

Use the [FCC model selection](fcc-model-selection.md) for the Einstein
and acoustic–Einstein trials and the [Bigdeli FCC benchmark](#required-bigdeli-fcc-benchmark)
for new Al fits. Retain [JANAF](https://janaf.nist.gov/tables/Al-index.html) (Al-002 crystal,
Al-003 liquid), [Desai](https://doi.org/10.1007/BF00503647), and SGTE
([Dinsdale](https://doi.org/10.1016/0364-5916(91)90030-N)) as evaluated
comparisons. JANAF's liquid table includes a metastable/glass continuation
below melting; it does not establish measured undercooled \(C_p\).
Benchmark the eventual reloaded fit against both SGTE and
[He et al. (2021)](https://doi.org/10.1016/j.calphad.2021.102250) over
their stated ranges, with matched Gibbs reference conventions.

## Installed aluminum

[LC-steels](../../LC-steels-thermo.xml) uses the unchanged **FCC dilation,
published-gap liquid, and neutral Al I gas** cases from `al-joint-energy-001`.
The transfer performed no optimization or reweighting. The FCC `AL:VA`
and gas `AL` terms come from LCRefState. The liquid `AL:VA` pair carries
the complete CEF unary energy once in SUBG `MQMG`. The detached CEF check
used one `THETA` and one `GD`; the companion `AL-LIQUID` registry entry
contains only the electronic and affine terms.

The new `FCC_A1,AL:C` endmember is a site-weighted initializer:

$$
G^{\mathrm{FCC}}_{\mathrm{AL:C}}
  = n_{\mathrm{metal}}G_{\mathrm{HSER,Al}}
    + n_{\mathrm{interstitial}}G_{\mathrm{HSER,C}},\qquad
n_{\mathrm{metal}}=n_{\mathrm{interstitial}}=1 .
$$

This is J per mole of formula units; pycalphad divides by two at the
occupied `AL:C` endpoint for J per mole of atoms. `FCC_A1,AL:VA` has one
occupied site per formula unit. Al enters the metal sublattice in FCC,
the cation sublattice in SUBG liquid, and the atomic gas sublattice.
Pure Al liquid has unit stoichiometric factor and the neutral Al–Al,
Al–C and Al–Fe liquid quadruplets use coordination six. These are
initialization choices; Al-containing alloy equilibria, vacancy
energetics and interactions involving Al have not been assessed. The
separate Al volume review remains separate. The installation has no
condensed Al pressure term, Al in BCC/HCP, or additional gas species.

### Equations and reference conventions

With \(T\) in kelvin, \(R=8.3145\) J/(mol·K), and the unary basis of
one mole of Al atoms, the parent FCC model uses

$$
\begin{aligned}
C_v &= 3R\left[w\frac{T^3}{(T^2+\theta_A^2)^{3/2}}
             +(1-w)\frac{x^2e^{-x}}{(1-e^{-x})^2}\right]+\gamma_e T,
& x &= \theta_E/T, \\
D_S &= T V_m B_S \alpha_V^2,
& C_p &= C_v+\frac{2D_S}{1+\sqrt{1+4D_S/C_v}},\\
G(T)&=\int_{T_r}^{T}C_p(u)\,du
       -T\left[S_r+\int_{T_r}^{T}\frac{C_p(u)}{u}\,du\right],
& (T_r,S_r)&=(298.15\,\mathrm K,\ 28.3\,\mathrm{J/(mol\,K)}).
\end{aligned}
$$

The fixed parameters are \(\theta_A=84.71546872986514\) K,
\(\theta_E=238.70316149382873\) K, \(w=0.6291614066627051\),
and \(\gamma_e=0.0010212466104680513\) J/(mol·K²).
The original dilation inputs \(V_m,B_S,\alpha_V\) are in m³/mol, Pa,
and K⁻¹; see the [dilation construction](fcc-model-selection.md#thermal-expansion-correction-supported-range).
They continue to define the selected \(C_p\) between 7.152 and 933.25 K.
The XML uses a degree-eight interpolant of \(C_p/T\) through nine
Chebyshev–Lobatto nodes on each source interval (subdivided to at most
12 K). The interpolant has coefficients \(q_i\) in J/(mol·K²),
on the local coordinate \(z=(T-a)/d\), \(d=b-a\). Bounds are
lower-inclusive and upper-exclusive. The exact stored form is

$$
G(T)=H(a)-TS(a)-d^2\sum_{i=0}^{8}\frac{q_i z^{i+2}}{(i+1)(i+2)},
\qquad
S=-\frac{\partial G}{\partial T},\quad H=G+TS,\quad
C_p=-T\frac{\partial^2 G}{\partial T^2}.
$$

Below \(T_l=7.152\) K, the export continues the analytic \(C_v\) and
holds the leading low-temperature dilation scaling \(C_p-C_v\propto T^7\).
With \(r=\sqrt{T^2+\theta_A^2}\) and
\(\delta_l=C_p(T_l)-C_v(T_l)\), this gives

$$
\begin{aligned}
G_{\mathrm{cold}}={}&h_0-Ts_0+
  3Rw\left[2(r-\theta_A)-T\ln\frac{T+r}{\theta_A}\right]
  +3R(1-w)T\ln(1-e^{-\theta_E/T})\\
  &-\frac{\gamma_e T^2}{2}-\frac{\delta_l T_l}{56}(T/T_l)^8.
\end{aligned}
$$

The integration constants \(h_0,s_0\) match \(H,S\) at \(T_l\). Thus the
SER metadata reports \(H(298.15)-H(0)=4523.9097\) J/mol from this
continuation, separately from the zero of the installed \(H(298.15)\).
Above \(T_u=933.25\) K, the constant-\(C_p\) expression already used up
to melting is retained as a metastable numerical continuation to 10000 K:

$$
G_{\mathrm{hot}}=H(T_u)-T S(T_u)+C_p(T_u)
     [T-T_u-T\ln(T/T_u)] .
$$

Only the portion through 933.473 K is supported by the joint-energy review.
For the liquid and gas, the installed expressions at their reference
pressure are

$$
\begin{aligned}
G_E(T;\theta) &= \tfrac32 R\theta+3RT\ln(1-e^{-\theta/T}), \\
\Delta G_d(T)&=13398-RT-0.16597\,T\ln(T/1\,\mathrm K),\\
G_{\mathrm{liq}}(T)&=G_E(T;254\,\mathrm K)-\tfrac12\gamma T^2
       +h_{\mathrm{liq}}-T s_{\mathrm{liq}}
       -RT\ln[1+e^{-\Delta G_d/(RT)}],\\
G_{\mathrm{gas}}^\circ(T)&=h_{\mathrm{gas}}
 -RT\ln\!\left[
     \left(\frac{2\pi m kT}{h^2}\right)^{3/2}\frac{kT}{P^\circ}
     \sum_j (2J_j+1)e^{-hc\tilde\nu_j/(kT)}\right].
\end{aligned}
$$

Here \(\gamma=0.0009\) J/(mol·K²),
\(h_{\mathrm{liq}}=-14.974927682361958\) J/mol and
\(s_{\mathrm{liq}}=3.9332313820534486\) J/(mol·K) are fixed from
the parent; the linear coefficient multiplying \(T\ln(T/1\,\mathrm K)\)
in the gap is in J/(mol·K). The gas uses \(P^\circ=100000\) Pa,
\(h_{\mathrm{gas}}=323081.3342930935\) J/mol,
the CIAAW 26.9815384 Da atomic mass \(m\), and the 114 validated NIST Al I
levels \((\tilde\nu_j,J_j)\), with wavenumber expressed in m⁻¹.
\(k,h,c\) are Boltzmann's constant, Planck's constant and the speed of
light. Equal tabulated level energies share a Boltzmann factor with
summed degeneracy. The registry's linear gas term encodes the
translational normalization; no entropy offset was fitted. The fixed
1-bar gas reference supplies no gas pressure correction.

### Reload checks and the 1-bar comparisons

The CEF native seed, its XML reload and the full LC-steels reload all
reproduce the exact-temperature `G/H/S/Cp` checks from the energy parent.
The largest FCC reload differences were \(3.8\times10^{-10}\) J/mol in
\(G\) and \(3.7\times10^{-11}\) J/(mol·K) in \(C_p\), including the exact
source and interpolation knots and probes on both sides. The 101325 Pa
FCC–liquid crossing is **933.473 K**. Fusion at Schmidt's reported
933.25 K is **10.8582 kJ/mol**, 0.1582 kJ/mol above the measured value.
All pre-existing database parameters and reference symbols are unchanged.
The Fe–C-only Gibbs expressions match exactly, and the 1771.16490 K
peritectic and its three compositions reproduce the prior XML.

Bigdeli Table 2 (`Al_II.TDB`, vacancy-subtracted) is primary;
Table 1 (`Al_I.TDB`, bulk) is the companion. At 1 bar, both are evaluated
with the fixed supplementary coefficients and

$$
G_{\mathrm{Bigdeli}}=G_E(T;\theta)+\sum_n c_n T^n+LT+MT\ln(T/1\,\mathrm K).
$$

The coefficient units are J/(mol·K\(^{n}\)) for \(c_n\) and J/(mol·K)
for \(L,M\). The fixed coefficients below come from `source.supplement`
in the [hash-verified JSON records](#required-bigdeli-fcc-benchmark).
Unlisted coefficients are zero.

| Published model and branch | Nonzero \(c_n\), in order of listed \(n\) | \(L\) | \(M\) |
|---|---|---:|---:|
| Table 2, lower (\(n=0,2,3,5\)) | −8135.07320349102, −0.001232482297838943, −8.337563488450832e−7, −3.315710803609382e−14 | 0 | 0 |
| Table 2, upper (\(n=0,-5,-11\)) | −17360.23, −2.7415e17, 2.2173e35 | 78.483026 + 12.065 | −12.065 |
| Table 1, lower (\(n=0,2,3,5\)) | −8204.58041223753, −0.002225654613758721, −3.705975801769394e−8, −2.846094745419754e−13 | 0 | 0 |
| Table 1, upper (\(n=0,-5,-11\)) | −13613.757, −6.3359e16, 1.0865e34 | 56.52431 + 9.07440906698128 | −9.07440906698128 |

Table 2 uses \(\theta=281\) K,
with the upper branch starting at 1200 K; Table 1 uses 287 K, with
the upper branch starting at 933.47 K. Both models stop before 6000 K.
The reloaded comparison keeps the analytic extension below 298.15 K
separately flagged. At the knots it preserves the source steps
(Table 2: \(\Delta H=-36.36\) J/mol; Table 1: \(-3.343\) J/mol),
and reports both Bigdeli continuations above the reviewed Al interval
without scoring Al XML there. For
absolute comparisons only, subtract the same \(H_{\rm Bigdeli}(298.15)\)
from the benchmark \(G\) and \(H\); entropy and \(C_p\) stay on the
source convention. Enthalpy increments retain each observation's
reported reference temperature.

| Comparison | Installed Al | Table 2 | Table 1 |
|---|---:|---:|---:|
| FCC \(C_p\) RMSE, 337 observations (J/(mol·K)) | 0.228 | 0.509 | 0.546 |
| FCC \(C_p\) RMSE, 32 observations below 60 K (J/(mol·K)) | 0.056 | 0.558 | 0.602 |
| FCC \(C_p\) at 933.25 K (J/(mol·K)) | 31.749 | 31.916 | 33.414 |
| Independent Ditmars \(\Delta H\) RMSE (J/mol) | 69.6 | 35.0 | 49.2 |
| McDonald solid \(\Delta H\) RMSE (J/mol) | 184.5 | 153.2 | 111.5 |

### How to improve the fit

1. Resolve the integrated near-melt solid discrepancy using independent
   drop calorimetry and high-temperature \(C_p\). Hold Ditmars and
   Kramer–Nölting out by source; require improvements in their combined
   comparison and in fusion without losing the low-temperature advantage
   or the melting constraint. Table 1's match to Schmidt's endpoint
   alone does not resolve the discrepancy.
2. Check the liquid's high-temperature enthalpy slope. The published
   gap retains an independent Leitner enthalpy RMSE of about 844 J/mol.
   Use whole-source pulse-heating and liquid \(C_p\) at overlapping
   pressures to distinguish reference shifts from a temperature-dependent
   shape error. Existing independent \(C_p\) coverage above about 1100 K
   is sparse.
3. Use species-resolved vapor pressure with independent calorimetry to
   test the extrapolated liquid–gas crossing. The fixed neutral-gas
   model gives 2765.73 K at 1 bar versus JANAF's 2790.812 K; this
   difference is outside the reviewed liquid range and cannot by
   itself distinguish errors in vapor speciation and liquid enthalpy.

### Replay

The local `al-installation-001` review bundle records source/candidate
hashes, the prior XML and registry, CEF/native parity, and the raw and
aligned Bigdeli comparisons. To replay into a new directory:

```sh
al=librecalphad_databases/LC-steels_validation/AL
PYTHONPATH="$PWD" MPLBACKEND=Agg python -B "$al/stage_installation.py" \
  --prior "$al/al-installation-001/prior.xml" \
  --refstates ../librecalphad-refstates \
  --energy-parent "$al/al-joint-energy-001" \
  --fcc-parent "$al/al-fcc-dilation-cp-001" --cp-parent "$al/al-joint-cp-001" \
  --output "$al/al-installation-replay"
```

The validated JSON source snapshots are in `al-joint-energy-001/inputs`;
the primary and companion Bigdeli records have SHA-256
`a04c31074d1fab2ddd3898ed65c76216ef93c4362c4d3acb6a4968e870ea394b`
and `e6ae100ff795d413a4a72c1d42dc9d9c499cd2aaff620a0d29f6812be09594c3`,
respectively. Run the [catalog](../../../docs/database-testing.md) against
the prior XML; the installation passes all 48 rows.

## Required Bigdeli FCC benchmark

Compare each new FCC Al candidate with [Bigdeli et al. (2019)](https://doi.org/10.1016/j.calphad.2019.02.008)
at 100000 Pa, and repeat the comparison on a reloaded export when available.
Use [Table 2 / `Al_II.TDB`](https://github.com/mfrichtl/ESPEI-datasets/blob/f8b2c3e2c2f81d16d25d116a6c6a8e2ec3d3ba8d/datasets/1-unary/Al/evaluated/AL-GIBBS_MODEL_EINSTEIN_TEMPERATURE-FCC_A1-Bigdeli2019-table-2.json)
(Fig. 5 curve I) as the primary published baseline: the fit uses a
vacancy-subtracted description and DFT-based continuation through its
1200 K breakpoint. Use [Table 1 / `Al_I.TDB`](https://github.com/mfrichtl/ESPEI-datasets/blob/f8b2c3e2c2f81d16d25d116a6c6a8e2ec3d3ba8d/datasets/1-unary/Al/evaluated/AL-GIBBS_MODEL_EINSTEIN_TEMPERATURE-FCC_A1-Bigdeli2019-table-1.json)
(curve II) as the bulk-calorimetry companion with a 933.47 K breakpoint.
Neither curve supplies independent experimental evidence or enters the
objective. Desai informed the published models; use primary observations
and whole-source holdouts to judge experimental agreement.

From the repository root, evaluate the archived Table 2 model with the
following command. The CSV is written to stdout; save it with the run
evidence. Select the Table 1 JSON for the companion curve.

```sh
python librecalphad_databases/LC-steels_validation/AL/bigdeli_baseline.py \
  ../ESPEI-datasets/datasets/1-unary/Al/evaluated/AL-GIBBS_MODEL_EINSTEIN_TEMPERATURE-FCC_A1-Bigdeli2019-table-2.json \
  7.152 100 298.15 874.04 933.47 1199.999 1200 1200.001
```

- Report both fixed \(G=G_\mathrm{Einstein}+\sum_n c_nT^n+LT+MT\ln(T/1\,\mathrm K)\)
  equations with their selected coefficients, units, bounds and the
  run's dataset hashes. The [source audit](https://github.com/mfrichtl/ESPEI-datasets/blob/f8b2c3e2c2f81d16d25d116a6c6a8e2ec3d3ba8d/source-data/Bigdeli2019-fcc-aluminum.md#model-records-and-numerical-conventions)
  documents the negative Einstein exponent from the text, the preferred
  full-precision supplementary coefficients, and the branch discrepancies.
  The evaluator uses \(R=8.3145\) J/(mol·K) with the upper branch taking
  precedence at an exact knot, and derives \(H,S,C_p\) from each branch.
- Compare \(C_p\) on the same grid and at selected experimental temperatures,
  including a low-temperature detail. Preserve the `analytic_extension`
  flag below 298.15 K: direct loading of the supplied TDBs can lose
  lower-branch terms there. State coverage and report stable-region
  deviations separately from superheated FCC (melting to 1200 K) and
  the continuation above 1200 K. Break lines at source/candidate
  discontinuities; plot measured observations as unconnected points.
  Keep both one-sided knot checks where a candidate covers them;
  leave unavailable candidate ranges unscored.
- Compare \(H(T)-H(T_\mathrm{ref})\) with the same reference temperature
  and matched mole-of-Al basis. Identify intervals that cross a source
  or candidate branch jump. For \(G,H,S\) comparisons at a fixed reference,
  document any affine conversion and retain raw model outputs.
  Do not apply supplementary `ELEMENT AL` metadata as offsets.
  The baseline supplies no liquid or pressure dependence and no
  independent melt temperature, fusion enthalpy, or molar volume.

## Liquid model selection

Use the equal-degeneracy two-state model for the pure-Al `LIQUID`
endmember. This follows the liquid-amorphous parameterization of
[He et al. (2021), §3.2.1 and Table 4](https://doi.org/10.1016/j.calphad.2021.102250)
and the form used for the existing Fe and C pure-liquid endpoints in
[LC-steels](../../LC-steels-thermo.xml). The two states approximate
vibrational motion in amorphous-like local environments and
translational motion in liquid-like environments. Their changing
populations contribute to \(C_p\) near and above melting. They are
internal states of one phase; the model does not assert a separate
equilibrium amorphous phase or measured undercooled Al behavior.

Use the following form for a constrained candidate:

\[
\begin{aligned}
G_\mathrm{LIQUID}(T) &=
G_\mathrm{Einstein}(T;\theta_E) - \tfrac12\gamma T^2
+ h_0-Ts_0 -RT\ln\!\left[1+\exp\!\left(-\frac{\Delta G_d(T)}{RT}\right)\right],\\
G_\mathrm{Einstein}(T;\theta_E)&=
\tfrac32 R\theta_E +3RT\ln\!\left[1-\exp(-\theta_E/T)\right],\\
\Delta G_d(T)&=A-BT+C\,T\ln(T/1\,\mathrm K).
\end{aligned}
\]

Here \(T\) and \(\theta_E\) are in kelvin, \(G_\mathrm{LIQUID}\),
\(\Delta G_d\), \(A\), and \(h_0\) are in J/mol Al, \(R,B,C,s_0\)
are in J/(mol Al·K), and \(\gamma\) is in J/(mol Al·K²).
\(\Delta G_d\) is \(G_\mathrm{liquid\text{-}like}-G_\mathrm{amorphous\text{-}like}\).
\(\theta_E\) sets an effective vibrational baseline, and \(\gamma T\)
approximates electronic \(C_p\) in the measured liquid range. \(A\)
sets the zero-temperature gap in the model, \(B\) sets its linear
entropy term, and \(C\) controls the difference between the two states'
heat capacities (\(\Delta C_p=-C\)). The total liquid \(C_p\) is
\(-T\,\partial^2 G_\mathrm{LIQUID}/\partial T^2\) at fixed pressure.
Fit and review the liquid response over the measured stable-liquid
range, with the FCC–liquid crossing checked separately.

Use the [archived He et al. Table 4 model](https://github.com/mfrichtl/ESPEI-datasets/blob/878113705f0e55581b4af78c9b60359b6f32e68e/datasets/1-unary/Al/evaluated/AL-GIBBS_MODEL_EINSTEIN_TEMPERATURE-LIQUID-He2021-table-4.json)
for verified comparison and fixed inputs. With the FCC candidate fixed,
compare the published two-state shape
with a trial that releases only \(A\), keeping \(\theta_E,\gamma,B,C\)
fixed initially. He et al. used \(B=R\), the communal entropy; treat
that as a model choice, not an independently measured state entropy.
Use McDonald's enthalpy slope and independent Cp checks to judge
whether a change to the state population is supported before freeing
another coefficient. Set \(h_0,s_0\) in the declared FCC reference with
the fusion and melting constraints; they do not modify \(C_p\). Do
not carry over He et al.'s affine terms into this calibration or infer
the glass entropy from the stable-liquid data. A constant-\(C_p\) curve
is a diagnostic comparator only.

For detached unary CEF review, use a compatible all-fixed Cp review
bundle for the selected liquid coefficients. The
[nonstable unary baseline workflow](../../../docs/nonstable-unary-baselines.md)
then transfers \(\Delta G_d\) once via native `GD`.
For a later SUBG review, follow the existing Fe/C convention of
including the full unary Gibbs energy once in the pure `MQMG` endpoint.
Verify \(G/H/S/C_p\) parity on a declared mole-of-Al basis before and
after XML reload, including the melting neighborhood. Successful
unary `GD` evaluation alone does not establish SUBG parity.

## Neutral monatomic gas

Use `GAS`, `AL` on one unit site, for neutral atomic Al (Al I). This
follows the [neutral Fe gas model](../FE/README.md#installed-neutral-fe-i-partition-sum).
Al₂, ions, and oxide species are outside this endmember's scope.

[Wagman et al. (1968), Table 29(1), printed p. 207 (PDF p. 213)](https://doi.org/10.6028/nbs.tn.270-3)
lists neutral `Al` in state `g` in row 2, directly below `Al` in state
`c`. The five [disabled `P207R02` records](https://github.com/mfrichtl/ESPEI-datasets/tree/master/datasets/1-unary/Al/non-equilibrium-thermochemical/Wagman1968)
preserve the evaluated row on a source placeholder. It gives, per mole
of Al atoms:

| Quantity | SI value | Reference |
|---|---:|---|
| \(\Delta_\mathrm f H^\circ(298.15\,\mathrm K)\) | 326.352 kJ/mol | FCC Al at 298.15 K |
| \(\Delta_\mathrm f H^\circ(0\,\mathrm K)\) | 324.009 kJ/mol | Crystalline Al at 0 K |
| \(\Delta_\mathrm f G^\circ(298.15\,\mathrm K)\) | 285.767 kJ/mol | FCC Al at 298.15 K |
| \(H^\circ(298.15\,\mathrm K)-H^\circ(0\,\mathrm K)\) | 6.920 kJ/mol | Gas at 0 K |
| \(S^\circ(298.15\,\mathrm K)\) | 164.431 J/(mol·K) | Wagman's ideal-gas standard state |
| \(C_p^\circ(298.15\,\mathrm K)\) | 21.380 J/(mol·K) | Wagman's ideal-gas standard state |

Use these as historical checks. The formation Gibbs energy follows
from the formation enthalpy and the gas–FCC entropy difference to
printed precision. The two formation enthalpies are likewise connected
by the gas and FCC thermal increments. Do not count them as independent
constraints or treat the single \(C_p^\circ\) value as a temperature
series. The source defines an ideal gas at unit fugacity; the archived
pressure is nominal 101325 Pa. Match the gas pressure convention
explicitly when comparing with 1-bar tables.

For a first detached candidate, use ideal monatomic translation
(\(C_{p,\mathrm{trans}}=5R/2\)) and an electronic partition sum with
weights \(2J+1\) from one verified Al I inventory. The
[source audit](https://github.com/mfrichtl/ESPEI-datasets/blob/710604a3032d1633a612e955acb1a6e1a234471f/source-data/Al-gas-spectroscopy-and-thermochemistry.md#spectroscopic-inputs)
crosswalks the 28 Handbook levels to the 114 bound ASD levels. The
Brown–Evenson interval is a possible replacement for the second level.
Include the ground-term fine structure and verify level coverage over
the selected temperature range. Prefer a modern FCC-to-atom enthalpy
anchor: [NIST WebBook](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7429905&Mask=1)
gives CODATA \(330\pm4\) kJ/mol and JANAF \(329.70\) kJ/mol at 298.15 K.
Keep [JANAF Al-005](https://janaf.nist.gov/tables/Al-005.html) as the
1-bar thermal comparison; these evaluations are not independent
replicates. Cite the selected level and thermochemical JSON files in
the run provenance.

Compare candidate and XML-reloaded \(G/H/S/C_p\) at matched reference
conditions. If reviewing vapor equilibrium, verify that
\(RT\ln(p_\mathrm{Al}/p^\circ)\) enters the atomic gas chemical potential
once. Check against vapor-pressure evidence with identified species
and flag the liquid extrapolation beyond the calorimetry range; the
room-temperature Wagman row does not validate boiling or total vapor
pressure.

## First three-phase Cp review

Use the same explicit selection in the matched control and expanded
trials: all 337 verified FCC observations (the 68 Downie–Martin, 66
Giauque–Meads, 189 Takahashi and 14 Schmidt rows), and all 17 Schmidt
liquid observations. Keep repeated temperatures, both 933.25 K phase
branches, original source temperatures and nominal source pressures.
Takahashi's five series share one source lineage; show both per-series
and combined diagnostics. Use pointwise relative residuals
\(r_i=(C_{p,\mathrm{model}}-C_{p,\mathrm{obs}})/C_{p,\mathrm{obs}}\)
without extra source weights, pressure corrections, or synthetic targets.
Report source imbalance; the relative objective gives small \(C_p\)
values more absolute leverage.

No parameter is shared by the agreed FCC, liquid, and gas shapes.
The joint experimental objective is \(\sqrt{\sum_\mathrm{FCC}r_i^2+
\sum_\mathrm{liquid}r_i^2}\), minimized by fitting the two disjoint
blocks with `fit_heat_capacity_candidate`. This is a Cp-only review:
Schmidt liquid \(C_p\) enters the trial that releases \(A\); it is not
an independent holdout for that trial. Keep \(\theta_E,\gamma,B,C\)
fixed to He Table 4 (with \(B=R\)); use a positive trial gap and check
its sensitivity on the measured liquid range. Keep McDonald, Ditmars,
Leitner, fusion and both Bigdeli descriptions outside the objective.
Use the nominal 1-bar JANAF gas table only to score the fixed Al I
partition shape (ASD bound-level inventory as archived, with bracketed
estimates retained). No independent gas calorimetry is available to
optimize the gas. Cp cannot determine Gibbs offsets or phase crossings.

The first detached run, `al-joint-cp-001`, retained all 354 experimental
rows, including 229 FCC rows below 298.15 K. Its control and expanded
joint relative norms were 2.55886 and 2.52338. All optimization blocks
converged; the published liquid control and the gas evaluation were
all-fixed. The local run bundle contains the selected source JSON and
hashes, the four condensed candidate reports, the fixed gas comparison,
and the standalone `report.html`.

- **FCC:** Releasing \(q\) reduced \(C_p\) RMSE from 1.192 to
  1.002 J/(mol·K) overall and from 1.856 to 0.287 J/(mol·K) at and
  above 600 K. Below 100 K, RMSE remained about 0.98 J/(mol·K).
  Ditmars and McDonald enthalpy RMSEs fell from 0.253 to 0.045
  and 0.430 to 0.157 kJ/mol respectively. The high-temperature
  correction is supported by those increments; review the acoustic
  baseline before selecting a full-range FCC shape.
- **Liquid:** Releasing \(A\) gave 10.900 kJ/mol and reduced Schmidt
  \(C_p\) RMSE from 1.466 to 0.523 J/(mol·K). The McDonald liquid
  enthalpy slope worsened: RMSE rose from 0.240 to 0.470 kJ/mol
  within the fitted \(C_p\) range, and from 0.642 to 1.076 kJ/mol
  over all nine within-liquid differences. Keep the published gap
  as the reference case for later enthalpy/fusion review.
- **Gas:** The fixed 114-level evaluation gave 0.229 J/(mol·K) RMSE
  against 65 positive-temperature JANAF entries from 100 to 6000 K
  at 1 bar. This is comparison agreement with an evaluation.

These are unapproved shape comparisons. The run does not assign Gibbs
offsets, compare an FCC-referenced liquid enthalpy after calibration,
or establish export parity.

### FCC acoustic follow-up

The local `al-fcc-acoustic-cp-001/report.html` reviews the
[weighted acoustic–Einstein shape](fcc-model-selection.md#weighted-acousticeinstein-trial).
The fit reused the exact 337 FCC objective rows, including 229 below
298.15 K. All five coefficients were fitted together, with no synthetic
targets, and the FCC relative norm fell from 2.52226 for the expanded
Einstein parent to 0.53370. The fitted acoustic weight is 0.563,
with crossover scale 82.25 K and Einstein scale 247.53 K.

| \(C_p\) RMSE (J/(mol Al·K)) | Expanded Einstein | Acoustic–Einstein | Bigdeli Table 2 | Bigdeli Table 1 |
|---|---:|---:|---:|---:|
| Below 60 K | 0.268 | 0.068 | 0.558 | 0.602 |
| 60–100 K | 1.486 | 0.316 | 0.409 | 0.315 |
| Below 298.15 K | 1.181 | 0.438 | 0.560 | 0.570 |
| 298.15–600 K | 0.486 | 0.886 | 0.372 | 0.473 |
| At and above 600 K | 0.287 | 0.793 | 0.393 | 0.521 |
| All 337 rows | 1.002 | 0.602 | 0.509 | 0.546 |

At 20.08 K, the acoustic trial predicts 0.219 J/(mol Al·K) against
0.230 measured and 0.093 from the expanded parent. The cold-end gain
comes with a systematic low bias from 298.15 to 600 K. The independent
Ditmars and McDonald enthalpy RMSEs rise from 0.045 to 0.360 and
0.157 to 0.462 kJ/mol Al, respectively, using their original FCC
zeros at 273.15 and 298.15 K. Keep the acoustic trial as evidence
for the low-temperature lattice contribution. The high-temperature
and enthalpy regressions leave it unselected as a full-range shape.
The report retains both unchanged parent shapes, the fixed 1-bar
benchmarks, source hashes, and independent \(C_p\) and enthalpy
integration checks.

### FCC thermoelastic dilation follow-up

The detached `al-fcc-dilation-cp-001/report.html` reviews the
[thermoelastic replacement for \(qT^4\)](fcc-model-selection.md#thermal-expansion-correction-supported-range).
The fit uses modeled \(C_v\) to convert the fixed adiabatic moduli to
isothermal moduli and refits only \(\theta_A,\theta_E,w,\gamma_e\).
The same 337 calorimetry rows, including 229 below 298.15 K, give a
fractional-residual norm of **0.27172**, versus **0.53370** for the
acoustic parent and **0.38654** for dilation at the parent coefficients.
The refitted scales are \(\theta_A=84.7155\) K and
\(\theta_E=238.7032\) K, with \(w=0.62916\) and
\(\gamma_e=0.00102125\) J/(mol Al·K²).

| \(C_p\) RMSE (J/(mol Al·K)) | Dilation, refit | Dilation, fixed | Acoustic + \(qT^4\) | Einstein + \(qT^4\) | Bigdeli Table 2 | Bigdeli Table 1 |
|---|---:|---:|---:|---:|---:|---:|
| Below 60 K | 0.056 | 0.070 | 0.068 | 0.268 | 0.558 | 0.602 |
| 60–100 K | 0.135 | 0.368 | 0.316 | 1.486 | 0.409 | 0.315 |
| 298.15–600 K | 0.263 | 0.396 | 0.886 | 0.486 | 0.372 | 0.473 |
| At and above 600 K | 0.422 | 0.412 | 0.793 | 0.287 | 0.393 | 0.521 |
| All 337 rows | 0.228 | 0.284 | 0.602 | 1.002 | 0.509 | 0.546 |

The refit improves on the acoustic parent at low and high temperatures
but remains worse than the expanded Einstein parent at and above 600 K.
At 933.25 K it predicts 31.749 J/(mol Al·K), 1.651 below Schmidt.
Holding the 925 K modulus flat raises this prediction by only
0.0177 J/(mol Al·K). The flat cold alternative changes \(C_p\) by
less than \(10^{-10}\) J/(mol Al·K) at the selected observations.
Only the Schmidt endpoint is above the tabulated modulus range.

The independent Ditmars and McDonald FCC enthalpy errors fall from
0.360 and 0.462 kJ/mol Al for the acoustic parent to 0.070 and 0.185
for the refit, using the original FCC zeros at 273.15 and 298.15 K.
The all-fixed dilation case gives lower errors, 0.026 and 0.140 kJ/mol Al,
while the expanded Einstein parent gives 0.045 and 0.157 kJ/mol Al.
These holdouts and both Bigdeli curves are outside the Cp objective.
The \(C_p\) gain and solid enthalpy recovery are partial at the hot
end; the refit is a shape candidate for review. It has no calibrated
Gibbs reference or database export.

Replay from the repository root using the two complete parent bundles
and a new output directory:

```sh
al=librecalphad_databases/LC-steels_validation/AL
PYTHONPATH="$PWD" MPLBACKEND=Agg python -B "$al/fit_fcc_dilation.py" \
  --datasets ../ESPEI-datasets \
  --acoustic-parent "$al/al-fcc-acoustic-cp-001" \
  --joint-parent "$al/al-joint-cp-001" \
  --output-dir "$al/al-fcc-dilation-cp-replay"
```

The bundle contains the direct-fit candidate, matched observation and
plot grids, reconstructed thermoelastic inputs, independent enthalpy
quadrature checks, unshifted Bigdeli branch probes, and the standalone
comparison report. The manifest hashes the source snapshots and evidence.

### FCC monovacancy sensitivity

The detached `al-fcc-monovacancy-001/report.html` adds dilute equilibrium
monovacancies to the dilation candidate as an all-fixed evaluation. The
[archived Khellaf et al. parameters](https://github.com/mfrichtl/ESPEI-datasets/blob/ec881bb786509171e6700b9889f318a25af451ae/source-data/Khellaf2002-aluminum-monovacancies.md)
give \(h_f=0.65\) eV per vacancy and \(s_f/R=0.76\). The
[overlap scenario](fcc-model-selection.md#detached-equilibrium-monovacancy-sensitivity)
uses the reported formation-to-atomic-volume ratio of 0.62 to remove
the modeled monovacancy expansion before adding its isobaric \(C_p\).
Lu combines lattice and macroscopic expansion, so the amount already
represented by its fitted expansivity is unresolved.

| Diagnostic | Dilation parent | Add vacancies to unchanged dilation | Remove modeled expansion overlap |
|---|---:|---:|---:|
| Overall \(C_p\) RMSE (J/(mol Al·K)) | 0.228 | 0.211 | 0.225 |
| \(C_p\) RMSE at and above 600 K (J/(mol Al·K)) | 0.422 | 0.347 | 0.412 |
| Schmidt residual at 933.25 K (J/(mol Al·K)) | −1.651 | −1.292 | −1.618 |
| Ditmars enthalpy RMSE (kJ/mol Al) | 0.070 | 0.059 | 0.067 |
| McDonald enthalpy RMSE (kJ/mol Al) | 0.185 | 0.172 | 0.182 |

At 933.25 K the model gives \(x_v=6.61\times10^{-4}\) and adds
0.359 J/(mol Al·K) before accounting for possible overlap. The modeled
overlap lowers the dilation increment by 0.326 J/(mol Al·K), leaving a net
increase of 0.033 J/(mol Al·K) in that scenario. Both calculations leave
the \(C_p\) values below 100 K unchanged at numerical precision. This
sensitivity shows that the apparent gain depends strongly on the
thermoelastic reference, and neither case explains the endpoint.
Both 1-bar Bigdeli curves and their branch probes are retained.

Replay from the repository root using the completed dilation run and
the two archived monovacancy JSON inputs:

```sh
al=librecalphad_databases/LC-steels_validation/AL
PYTHONPATH="$PWD" MPLBACKEND=Agg python -B "$al/review_fcc_monovacancy.py" \
  --datasets ../ESPEI-datasets \
  --dilation-parent "$al/al-fcc-dilation-cp-001" \
  --output-dir "$al/al-fcc-monovacancy-replay"
```

### FCC molar volume and expansivity

The detached `al-fcc-volume-001/fcc-al-volume.xml` implements the
[Lu et al. atmospheric Table 1 row](https://github.com/mfrichtl/ESPEI-datasets/blob/master/datasets/1-unary/Al/volume/AL-VOLUME_MODEL_V0-FCC_A1-Lu2005-atmospheric-table-1.json)
as native `V0` and `VA` on occupied `FCC_A1` `AL:VA`, with site ratios
1:1 and one mole of Al atoms per mole of formula. The ambient pressure
reference is 101325 Pa. Use the unshifted pair:

\[
\begin{aligned}
V_m(T) &= (9.7743\times10^{-6}\,\mathrm{m^3/mol\ Al})\exp[A(T)],\\
A(T) &= (6.91213\times10^{-5})T
       + \frac{4.86802\times10^{-11}}{3}T^3 + \frac{0.413484}{T},\\
\alpha_V(T) &= \frac{d\ln V_m}{dT}
             = 6.91213\times10^{-5}+4.86802\times10^{-11}T^2-0.413484/T^2.
\end{aligned}
\]

Here \(T\) is in K, \(A\) is the dimensionless `VA`, and \(\alpha_V\) is
volumetric expansivity in \(\mathrm{K^{-1}}\). To compare with the archived
linear expansivity for cubic Al, use \(\alpha_V/3\). The `V0` prefactor
is not the physical volume at 298.15 K. All coefficients are from the
validated row; no fitting or pressure correction of observations was
performed.

| Temperature (K) | \(V_m\) (cm³/mol Al) | \(\alpha_V\) (\(\mathrm{K^{-1}}\)) |
|---:|---:|---:|
| 298.15 | 9.995969 | \(6.87972\times10^{-5}\) |
| 600 | 10.231011 | \(8.54976\times10^{-5}\) |
| 900 | 10.530274 | \(1.08042\times10^{-4}\) |

The model reproduces the five Cornish–Burke values replotted by Lu with
an RMSE of **0.0092 cm³/mol Al**. These are a source-reproduction check.
The RMSE against the 43 separate Leitner FCC density conversions at 2.3 bar
is **0.133 cm³/mol Al**; this uses the atmospheric curve without modeling
compression. Each volume series is scored once. The two digitized linear
expansivity series are separate comparisons; values outside the review
window are recorded as unscored. The unresolved Fig. 3(c) expansion scale
is excluded.

The XML is an isolated volume fixture with no assessed Gibbs energy.
pycalphad supplies the linear term \(V_m(T)(P-101325\,\mathrm{Pa})\);
the XML reload preserved `VM`, its derivative and the expected
\(G,H,S,C_p\) pressure increments. The usable review range is
**298.15 ≤ \(T\) < 933.47 K**. pycalphad can extrapolate single-interval
parameters despite the stored XML limits; `volume_and_expansivity`
enforces the reviewed range. The installed LC-steels database is unchanged.

Reproduce the volume-only bundle from the repository root with an
unused output directory:

```sh
python -m librecalphad_databases.LC-steels_validation.AL.fcc_volume \
  --datasets ../ESPEI-datasets/datasets/1-unary/Al/volume \
  --output-dir librecalphad_databases/LC-steels_validation/AL/al-fcc-volume-replay
```

`volume-expansivity.csv` provides \(V_m\) and \(\alpha_V\) on the checked
grid. `observation-comparisons.csv` retains the source pressures and
residuals, and the manifest hashes the five input JSONs and outputs.
The [thermal-expansion model review](fcc-model-selection.md#thermal-expansion-correction-supported-range)
uses the Gerlich–Fisher adiabatic modulus and the Lu volume model to
establish the conversion to \(B_T\) and its overlap, 298.15–925 K.
The volume-only run did not fit heat capacity.

## Detached joint Gibbs fit

`al-joint-energy-001/report.html` calibrates the common Gibbs reference for
FCC, two-state liquid, and neutral atomic gas. The FCC dilation candidate
retains its exact \(C_p\) shape and supplies
\(H_\mathrm{FCC}(298.15\,\mathrm K)=0\) and the CODATA entropy reference.
The [archived ITS-90 fixed point](https://github.com/mfrichtl/ESPEI-datasets/blob/f41b12e/source-data/Al-energy-reference-inputs.md)
imposes the FCC–liquid crossing at **933.473 K** and **101325 Pa**.
The FCC model holds the last fitted \(C_p\) constant only over the final
0.223 K to that crossing. Schmidt's fusion datum stays at its reported
933.25 K. The gas uses the fixed 114-level Al I partition sum, the CIAAW
atomic mass, and CODATA's 330 kJ/mol one-bar atomization anchor.

| Diagnostic | Published gap | Fusion pinned | Cp-tuned gap |
|---|---:|---:|---:|
| McDonald liquid enthalpy RMSE (kJ/mol) | 0.809 | 0.938 | 1.190 |
| McDonald within-liquid RMSE (kJ/mol) | 0.642 | 0.642 | 1.076 |
| Schmidt fusion residual (J/mol) | +158 | 0 | +232 |
| Schmidt liquid \(C_p\) RMSE (J/(mol·K)) | 1.466 | 1.466 | 0.523 |
| Leitner holdout enthalpy RMSE (kJ/mol) | 0.844 | 1.001 | 1.099 |

The published two-state gap gives the better enthalpy compromise.
Its near-ambient liquid offsets are \(h_0=-14.975\) J/mol and
\(s_0=3.93323\) J/(mol·K) in the equation above. The McDonald block
uses an explicit 200 J/mol review scale with equal row weights within
the block, and fusion uses the reported 100 J/mol scale. The
within-liquid comparison cancels the offsets and reuses the same
drops only as a diagnostic. Leitner uses its reported 2.3 bar and
nominal room-temperature FCC reference; the comparison makes no
condensed pressure correction. The 1-bar atomic liquid–gas crossing
at 2765.73 K is an extrapolation past the 1647.2 K drop-calorimetry
limit; the JANAF 2790.812 K evaluation is a comparison, not validation
against independent vapor-pressure measurements.

The report and its CSV files preserve the separate FCC enthalpy references,
both required Bigdeli comparisons, and independent \(G/H/S/C_p\) identities
and quadrature checks. This fit is detached numerical evidence; XML
export and reload parity are separate review steps.

```sh
al=librecalphad_databases/LC-steels_validation/AL
PYTHONPATH="$PWD" MPLBACKEND=Agg python -B "$al/fit_joint_energy.py" \
  --datasets ../ESPEI-datasets \
  --dilation-parent "$al/al-fcc-dilation-cp-001" \
  --cp-parent "$al/al-joint-cp-001" \
  --output-dir "$al/al-joint-energy-replay"
```

### Solid-side quartic sensitivity

The detached [frozen-dilation test](fcc-model-selection.md#frozen-dilation-quartic-sensitivity)
fits one amplitude \(q_*\) in \(q_*(T/933.25\,\mathrm K)^4\) to the
same 337 measured FCC \(C_p\) values. The complete acoustic–Einstein
and thermoelastic model and published-gap liquid are fixed. The
all-fixed endpoint case matches Schmidt's 33.40 J/(mol Al·K) at
933.25 K directly.

| Diagnostic | Frozen dilation | Quartic fit | Endpoint match |
|---|---:|---:|---:|
| FCC \(C_p\) at 933.25 K (J/(mol Al·K)) | 31.749 | 32.033 | 33.400 |
| FCC \(C_p\) RMSE, 600 K and above (J/(mol Al·K)) | 0.422 | 0.370 | 0.678 |
| Kramer–Nölting \(C_p\) RMSE (J/(mol Al·K)) | 0.274 | 0.210 | 0.518 |
| Pochapsky \(C_p\) RMSE (J/(mol Al·K)) | 1.373 | 1.243 | 0.657 |
| Ditmars enthalpy RMSE (J/mol Al) | 69.6 | 51.6 | 39.4 |
| McDonald solid enthalpy RMSE (J/mol Al) | 184.5 | 165.2 | 111.4 |
| Schmidt fusion residual at 933.25 K (J/mol Al) | +158.2 | +105.4 | −149.0 |
| \(G_\mathrm{liquid}-G_\mathrm{FCC}\) at 933.473 K (J/mol Al) | 0.0 | +12.8 | +74.1 |

The fit adds 0.284 J/(mol Al·K) at the endpoint, closing 17% of the
Schmidt gap. Its largest change at a measured temperature below 100 K
is \(3.45\times10^{-5}\) J/(mol Al·K). It improves independent Ditmars
enthalpy and moves fusion closer to the measurement, though it remains
just outside the reported ±100 J/mol interval. Forcing the Schmidt
endpoint worsens the broader hot-solid and Kramer–Nölting \(C_p\) scores
despite improving the enthalpy RMSEs. The result supports retaining the
small quartic as a sensitivity rather than enforcing the endpoint. Both
1-bar Bigdeli benchmarks remain out of the fit. The liquid was not
recalibrated, and no XML was generated.

**Bigdeli discrepancy.** At Schmidt's 933.25 K solid point, the bulk
Table 1 model gives 33.414 J/(mol Al·K), close to the measured 33.40;
the vacancy-subtracted Table 2 model gives 31.916. At 900 K, Table 1
instead overpredicts Schmidt (32.654 versus 31.80). Table 1 was optimized
against Desai's evaluated thermochemistry and has a much stronger
solid-side quartic term; the endpoint match does not come from the
above-melt continuation. Across the seven observations at 850–900 K,
the \(C_p\) RMSEs are 0.609 for Table 1, 0.544 for Table 2, and 0.488
for the quartic sensitivity. Table 2 does better on the independent
Ditmars enthalpy increments (35 versus 52 J/mol Al). Retain both as
comparison evidence. The quartic remains a sensitivity, so the existing
detached joint Gibbs fit stays the reference for export review.

Replay the standalone report and source-hashed evidence from the
verified joint-energy parent:

```sh
al=librecalphad_databases/LC-steels_validation/AL
PYTHONPATH="$PWD" MPLBACKEND=Agg python -B "$al/review_fcc_quartic.py" \
  --datasets ../ESPEI-datasets --energy-parent "$al/al-joint-energy-001" \
  --output-dir "$al/al-fcc-quartic-replay"
```

## Fit entry criteria

1. Archive and validate the original selected rows and comparison anchors
   in `ESPEI-datasets`. Record the mole-of-Al basis, reported pressure,
   temperature scale, sample/branch, and enthalpy reference. Use whole
   sources for holdouts. Preserve intervals for mean heat capacities and
   compare them as enthalpy differences over those intervals.
2. Use the [FCC Einstein comparison](fcc-model-selection.md#first-candidate-comparison)
   and fit validated `CPM` directly with libreCalphad's
   `fit_heat_capacity_candidate`. Verify coverage against the direct-fit
   inputs at the reported temperatures, including below 298.15 K. Report
   the exact selected shape and review the low-temperature and near-melting
   residuals before selecting a final form. Check export support and repeat
   the Bigdeli comparisons on the reloaded candidate.
3. In the subsequent Gibbs review, use the [two-state liquid candidate](#liquid-model-selection)
   over the measured stable-liquid interval. Evaluate McDonald's liquid drops
   as \(H_\mathrm{liq}(T)-H_\mathrm{FCC}(298.15\,\mathrm K)\). Use
   within-liquid differences as a slope diagnostic, without counting
   the same drops twice. Show agreement with Schmidt \(C_p\), identifying
   which candidate used it for fitting, and keep Leitner as a whole-source
   holdout. Do not manufacture point `CPM`
   rows by differentiating a published regression. Jointly check the
    separate melting and fusion constraints: set
    \(G_\mathrm{liq}(T_m)=G_\mathrm{fcc}(T_m)\) at the
    [ITS-90 Al fixed point](https://www.bipm.org/kcdb/comparison?id=1298)
    (933.473 K at standard atmospheric pressure), and compare the
    predicted same-temperature enthalpy difference against the calorimetric
    fusion value at its own reported temperature. Same-phase enthalpy
    increments cannot fix affine offsets.
4. Use the [LCRefState export workflow](../../../docs/unary-reference-state-export.md)
   after reviewing the candidate. Check positive-temperature \(G/H/S/C_p\)
   and the melting crossing on reloaded XML before any integration review.
