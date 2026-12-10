# Fe unary Gibbs energy with molar volume

**Keep the ambient Fe Gibbs fit.** Adding Lu's volume parameters with
pycalphad's linear pressure term leaves \(G,H,S,C_p\) and the transition
temperatures unchanged at 1 atm. At 1 bar the small changes come from
pycalphad using 1 atm as the pressure origin. Preserve the reference
conditions when integrating volume; adjusting the fitted Gibbs coefficients
would absorb a pressure-reference mismatch. The full compressible model
still requires engine support and separate pressure validation.

## Comparison

The baseline was the installed [`LC-steels-thermo.xml`](../../LC-steels-thermo.xml)
at `a7e80ec` (SHA-256
`05b42e96af9d472cbfe8dd2ab9a62cebf95b3abd60d99dece2fad718d4a0a058`).
It has no volume records. Two detached copies add, respectively, `V0` and
`VA` alone, or all four `V0`, `VA`, `VC` and `VK` terms. Both use the
same Lu et al. **pressure-paper** Table 1 set from the validated
`ESPEI-datasets` revision `e77c03a`:

- [BCC Fe–VA](https://github.com/mfrichtl/ESPEI-datasets/blob/e77c03a/datasets/1-unary/Fe/volume/FE-VOLUME_MODEL_V0-BCC_A2-Lu2005-pressure-table-1.json)
- [FCC Fe–VA](https://github.com/mfrichtl/ESPEI-datasets/blob/e77c03a/datasets/1-unary/Fe/volume/FE-VOLUME_MODEL_V0-FCC_A1-Lu2005-pressure-table-1.json)
- [Liquid Fe](https://github.com/mfrichtl/ESPEI-datasets/blob/e77c03a/datasets/1-unary/Fe/volume/FE-VOLUME_MODEL_V0-LIQUID-Lu2005-pressure-table-1.json)

There is one occupied Fe site per formula on all three selected endmembers.
`HCP_A3` is absent from the installed database; `GAS` was unchanged and
checked at the existing 1-atm vaporization anchor. No Gibbs parameters,
vacancy parameters, phase definitions or reference metadata were changed.
No optimization or comparison to measured high-pressure phase boundaries
was performed.

The calculation used pycalphad `0.12.0+twostate.981af50`. Let \(G_0\) be
the installed phase Gibbs energy, \(T\) the temperature in K and \(P\)
the pressure in Pa. On the occupied endmembers the added term with
`V0`/`VA` alone is

\[
V_r=V_0\exp(VA(T)),\qquad G=G_0+V_r(P-101325).
\]

Here \(V_0\) and \(V_r\) are in \(\mathrm{m^3/mol\ Fe}\), `VA` is
dimensionless and \(G\) is in \(\mathrm{J/mol\ Fe}\). At relaxed solid
vacancy fraction \(x\), native endmember weighting and atom normalization
give \(V=V_0\exp[(1-x)VA(T)]\) in the same equation. The two solid
site fractions were also minimized at fixed \(T,P\) before computing
phase crossings. The compared properties were \(S=-G_T\),
\(H=G-TG_T\), and \(C_p=-TG_{TT}\), using fixed-site derivatives for
occupied states and derivatives of the minimized energy for relaxed
states. Probes covered BCC 298.15–1840 K (including either side of the
Curie and 1811 K breakpoints), FCC 298.15–1780 K, and liquid
1780–3133.345 K; these are phase-constrained numerical probes and
include metastable conditions.

## Results

At 1 atm the largest differences were below \(10^{-9}\) J/mol Fe for
\(G,H\) and \(4\times10^{-13}\) J/(mol Fe·K) for \(S,C_p\).
For example, the occupied `VM` output changed from zero in the baseline
to 7.091035 cm³/mol for BCC at 298.15 K, 7.410834 cm³/mol for FCC at
1400 K, and 7.967725 cm³/mol for liquid at 1811 K. In the linear case
`VM` agrees with the pressure derivative of the total molar Gibbs
energy, including with the solid vacancies relaxed.

At 1 bar, adding the linear term corresponds to
\(-1325\,\mathrm{Pa}\times V\). Across the grid the maximum absolute
changes in \(G,H,S,C_p\) were 0.0121 J/mol, 0.00929 J/mol,
\(1.29\times10^{-6}\) J/(mol·K), and \(8.30\times10^{-7}\)
J/(mol·K), respectively. The 298.15 K occupied BCC enthalpy anchor
changed by −0.009287 J/mol. Relaxed crossings from the reloaded XML:

| Fe transition | Baseline (K) | Shift at 1 bar (K) | Shift at 10 MPa (K) | Shift at 100 MPa (K) |
|---|---:|---:|---:|---:|
| α BCC → γ FCC (A3) | 1183.559653 | +0.000141 | −1.0505 | −10.3345 |
| γ FCC → δ BCC (A4) | 1666.298126 | −0.000117 | +0.8724 | +8.6018 |
| δ BCC → liquid | 1809.150000 | −0.000054 | +0.4008 | +4.0554 |

All three shifts at 1 atm were below \(2\times10^{-11}\) K; the
liquid–gas crossing remained 3133.345 K there. Multiphase equilibrium
confirmed the expected condensed phase on either side of each ambient
crossing using ±1 K probes. Closer to melting, the multiphase solver
could select liquid on both sides by missing the dilute BCC vacancy
minimum, so the tabulated temperatures use the minimized
phase-by-phase Gibbs energies. The 10 and 100 MPa shifts illustrate the
linear model's pressure sensitivity.

With all four records present, pycalphad warns that it ignores the
compressible Gibbs contribution: the volume records supply ambient
`VM` but leave \(\partial G/\partial P=0\) for these phases. As an
independent check, the nonmagnetic published equation was evaluated
on the occupied volumes, with \(c=VC(T)\) in \(\mathrm{m^3/mol\ Fe}\),
\(\kappa_0=VK(T)\) in \(\mathrm{Pa^{-1}}\) and \(E_1\) the exponential
integral:

\[
E_1(V/c)-E_1(V_r/c)=(P-100000)\kappa_0e^{-V_r/c},\qquad
\Delta G=\frac{c}{\kappa_0}\left[e^{(V_r-V)/c}-1\right].
\]

At 298.15 K this equation gives BCC Fe \(\Delta G=0\) at 1 bar,
0.009396 J/mol at 1 atm and 7.069 kJ/mol at 1 GPa. It predicts
compression from 7.091 to 7.048 cm³/mol between 1 bar and 1 GPa;
neither native trial compresses the volume. Use a pressure-aware
implementation for that regime, then assess pressure-dependent
evidence before revisiting any fit.

Both detached XMLs passed the integrity scan and full stored-content
round-trip checks. Numerical XML reload differences were below
\(10^{-9}\) J/mol in \(G,H\) and \(5\times10^{-13}\) J/(mol·K) in
\(S,C_p\); `VM` was unchanged by serialization. The installed XML
passed all 24 catalog rows. Compared with that XML using `--against`,
each copy selected 11 affected rows. All 11 passed with the four-record
copy because the pressure term was inactive. With the linear copy, six
strict checks recorded the 1-bar reference difference: occupied α
enthalpy and entropy, the three condensed crossings, and enthalpy of
fusion. The installed database was left unchanged.
