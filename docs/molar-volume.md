# Reproducing Lu et al. molar volumes in pycalphad

Use the checked [ESPEI-datasets source records and audit](https://github.com/mfrichtl/ESPEI-datasets/blob/HEAD/source-data/Lu2005-volume.md).
Lu, Selleby and Sundman's [atmospheric assessment](https://doi.org/10.1016/j.calphad.2005.05.001)
(`05LUA`) and [pressure assessment](https://doi.org/10.1016/j.calphad.2005.04.001)
(`05LUB`) are separate model versions. The second paper uses **1 bar**
(\(100000\ \mathrm{Pa}\)) as the equation-of-state reference. The first says
atmospheric pressure; its digitized data are indexed at nominal **1 atm**
(\(101325\ \mathrm{Pa}\)). Preserve the source convention.

## Atmospheric assessment: integrate the coefficients

The atmospheric Table 1 gives the coefficients of the **volumetric** expansivity
\(3\alpha=a+bT+cT^2+dT^{-2}\), where \(\alpha\) is the linear expansivity.
Convert the scaled columns to SI first:

| Column | Multiply printed value by | SI unit |
|---|---:|---|
| \(V_0\) | \(10^{-6}\) | \(\mathrm{m^3/mol}\) |
| \(a\) | \(10^{-5}\) | \(\mathrm{K^{-1}}\) |
| \(b\) | \(10^{-8}\) | \(\mathrm{K^{-2}}\) |
| \(c\) | \(10^{-11}\) | \(\mathrm{K^{-3}}\) |
| \(d\) | \(1\) | \(\mathrm{K}\) |

An omitted term contributes zero. For temperatures \(T\) in kelvin, use the
dimensionless antiderivative

\[
A(T)=aT+\tfrac12 bT^2+\tfrac13 cT^3-d/T,\qquad \frac{dA}{dT}=3\alpha.
\]

`VA` is the integrated expansivity; there is no further factor of three.
pycalphad forms the nonmagnetic volume as \(V_0^\mathrm{TDB}\exp(VA(T))\).
Keep `V0` and the constant in `VA` as a pair:

- With an unshifted \(A(T)\) and a matching prefactor \(V_*\), enter
  `V0 = V_*` and `VA = A(T)`.
- To express the same curve with \(VA(T_r)=0\) at a chosen reference
  temperature \(T_r\), enter `V0 = V_* exp(A(T_r))` and
  `VA = A(T) - A(T_r)`. If the supplied \(V_0\) is already a physical
  volume at documented \(T_r\), use it directly with that shifted `VA`.
  The leading temperature in a TDB `PARAMETER` record sets the piecewise
  interval; it does not subtract \(A(T_r)\). Verify the pair against the
  published curve before assigning a numerical physical reference to a
  tabulated prefactor.

**Example: atmospheric BCC Fe.** The unshifted pair is
`V0 = 7.00790E-6` and
`VA = 3.42756E-5*T + 8.14005E-9*T**2 + 0.291672/T`.
It gives \(7.0919421\times10^{-6}\ \mathrm{m^3/mol}\) at 298.15 K and
\(7.3136715\times10^{-6}\ \mathrm{m^3/mol}\) at 1000 K. This is the
nonmagnetic curve used for the atmospheric BCC assessment; the paper
explicitly omitted the narrow measured Curie-temperature anomaly. When
comparing with a plot of linear expansivity, use
\(\alpha=\tfrac13\,d\ln(V_M)/dT\) at fixed pressure and composition,
with the applicable full volume model. Break comparisons at phase/branch
boundaries and stay within the source's range: low-temperature
extrapolation of \(1/T\) is not a physical model.

### Comparing with the original observations

The atmospheric paper often plots volume **derived from diffraction**.
If starting from the original lattice lengths \(a_\mathrm{lat}\),
\(c_\mathrm{lat}\), convert Å to m (\(\times10^{-10}\)) before using
the cell volume. With \(N_A\) the Avogadro constant, the molar volume
per mole of atoms is:

| Structure and cell convention | Volume |
|---|---|
| BCC conventional cubic cell (2 atoms) | \(N_A a_\mathrm{lat}^3/2\) |
| FCC conventional cubic cell (4 atoms) | \(N_A a_\mathrm{lat}^3/4\) |
| HCP primitive hexagonal cell (2 atoms) | \(N_A\sqrt{3}\,a_\mathrm{lat}^2c_\mathrm{lat}/4\) |

For density use \(V_M=M/\rho\) with molar mass \(M\) in
\(\mathrm{kg/mol}\) on the same basis as `VM`, and \(\rho\) in
\(\mathrm{kg/m^3}\). Use all independent density measurements as
molar-volume evidence. Archive each measurement with its composition,
temperature, pressure and reference convention; use its validated `VM`
conversion once, either for fitting or for comparison. Raw densities,
published density regressions, and dependent reductions of the same
measurements do not add weight. Keep volume observations and compression
observations separate, and document holds for unresolved composition,
normalization, or pressure support.

For cubic or isotropic linear expansion relative
to a known length at \(T_r\), use \(V(T)/V(T_r)=(1+\Delta L/L_r)^3\).
Do not use a single HCP axial expansivity as the polycrystalline
linear expansivity; from two axes the volume change is proportional
to \(a_\mathrm{lat}^2c_\mathrm{lat}\). Retain the measured reference
length, pressure and sample composition. These are conversions of
the same observations; a converted observation and its original
are not two fit targets.

## Pressure assessment: preserve the published parameter set

Tables 1 and 2 of the pressure paper already give `V0`, `VA`, `VK` and
`VC` in TDB form. The Thermo-Calc [Data Optimisation User Guide, v4.1,
pp. 55–56](https://thermocalc.com/wp-content/uploads/Documentation/Archive/2007-2014/V4-1/2014-v4.1-data-optimisation-user-guide-for-thermo-calc.pdf)
confirms the mapping with a BCC Fe example. Use the `VA` expression as
printed, including any constant, \(T^2\), \(T^3\) and \(\ln T\) terms.
`VK` is the 1-bar isothermal compressibility \(\kappa_0\) in
\(\mathrm{Pa^{-1}}\), not bulk modulus; `VC` is \(c(T)\) in
\(\mathrm{m^3/mol}\). Use pressure in Pa. A separately plotted bulk
modulus in GPa converts to Pa by multiplying by \(10^9\); invert only
when converting a bulk-modulus observation to compressibility.

For numerical comparison with the full pressure model, §2 defines
\(E_1(z)=\int_z^\infty e^{-x}\,dx/x\) (called `Ei` in the paper;
`scipy.special.exp1`). At fixed \(T\), use \(V_r=V_0\exp(VA)\),
\(c=VC\), \(\kappa_0=VK\), and solve on \(V>0\):

\[
E_1(V/c)=E_1(V_r/c)+(P-100000)\kappa_0\exp(-V_r/c).
\]

Then \(\kappa=\kappa_0\exp((V-V_r)/c)\) and the nonmagnetic pressure
contribution is \(\Delta G=c(1/\kappa-1/\kappa_0)\). The paper's
incompressible limit is \(V=V_r\),
\(\Delta G=V_r(P-100000)\). Its practical cutoff is
\(\kappa_0\le3\times10^{-13}\ \mathrm{bar^{-1}}=
3\times10^{-18}\ \mathrm{Pa^{-1}}\); it also floors \(c\) at \(V_r/40\)
if the positive-compressibility case would otherwise have \(V_r/c>40\).
These are the published Thermo-Calc model
equations, independently checked against plotted Fe and MgO curves in the
source audit. They are not a runtime claim about a specific Thermo-Calc
release. Match the chosen release's limiting rules before using them for
database extrapolation.

### pycalphad checks before using the records

1. Confirm the engine version and the phase/endmember mapping on a detached
   database. Evaluate `VM` on explicit endmembers and compare at the actual
   observation conditions. For an isolated `FE:VA` endmember with one
   occupied Fe site per formula, per-mole-of-formula and per-mole-of-atoms
   volumes agree. For MgO on a 1:1 formula, \(11.25\times10^{-6}\)
   \(\mathrm{m^3/mol\ MgO}\) corresponds to
   \(5.625\times10^{-6}\ \mathrm{m^3/mol\ atoms}\). Keep the compound
   basis explicit in both the volume and energy checks.
2. For magnetic volume, the pressure derivative of the magnetic Gibbs
   contribution is a separate term, \(V_\mathrm{mag}=(\partial
   G_\mathrm{mag}/\partial P)_T\). In the paper the pressure dependence of
   \(T_c\) enters the magnetic model; the atmospheric Table 1 gives
   \(\omega=dT_c/dP\) for FCC Co and FCC Ni in \(\mathrm{K/Pa}\).
   Reproducing their full curves requires the authors' compatible
   magnetic function, \(T_c(P)\), and moment. Adding `V0` and `VA` to a
   pressure-independent `TC` does not create that contribution. Verify
   it separately and avoid counting it both in `VA` and the magnetic
   model.
3. In the inspected pycalphad `0.12.0+twostate.981af50`, without `VK`
   the native correction is \(V_r(P-101325)\). That build evaluates
   `VM` with nonzero `VK` present but warns and returns zero
   volumetric Gibbs-energy contribution, with no high-pressure
   compression of `VM`. The 1-atm absence of an energy shift says
   nothing about high-pressure accuracy. At other pressures, check
   \(G,H,S,C_p\) and phase equilibria before deciding whether a fit
   needs revisiting. In particular, independently verify
   \(\partial G/\partial P\) and `VM` on the **same basis**: the installed
   code applies the site normalization to both `VM` and total `GM`.
   The raw zero-`VK` `model.models["vol"]` contribution is on the
   formula basis, before that normalization. An isolated nonmagnetic
   MgO model at 298.15 K gave \(5.6250\times10^{-6}\ \mathrm{m^3/mol\
   atoms}\) for both `VM` and \(\partial GM/\partial P\); differentiating
   the raw `vol` term gave twice that value, per mole of MgO.
4. Recalculate volume and the relevant energy properties after reloading the
   exported database. Keep checked source observations, published
   parameters, normalized parameters and predictions distinct in the run
   evidence. Preserve the existing TDB until there is a reviewed integration.

The [detached Fe unary comparison](../librecalphad_databases/LC-steels_validation/FE/molar-volume-review.md)
shows the effect of pycalphad's 1-atm pressure origin on an assessment
whose condensed-phase checks use 1 bar. Keep the pressure origin
consistent with the energy reference rather than refitting to remove
the offset.

### Differences to resolve before copying from `mf-volume.tdb`

The file combines source versions and contains expressions that differ
from the source tables. The atmospheric Fe BCC/FCC prefactors and
expansion terms and the pressure paper's corresponding parameters must
remain distinct. In particular:

| Endmember / parameter | Published source | `mf-volume.tdb` |
|---|---|---|
| BCC Fe `VC` | `05LUB` Table 1: `1.28E-6 + 5.1252E-13*T` | `1.1553E-6 + 4.20E-11*T`, the FCC expression |
| Liquid Fe `VA` | `05LUB` Table 1: `7.3272E-5*T + 5.3155E-9*T**2` | Second term is linear |
| Al and Co | `05LUA` Table 1: Al is FCC; `6.59035E-6` is HCP Co and `6.74979E-6` is FCC Co | The cited Al entry is in BCC, and the FCC Co row uses the HCP prefactor |
| BCC Mo `VA` cubic term | `05LUA` Table 1 integrated: `3.525533333E-13*T**3` | `3.525533E-2*T**3` |
| FCC Pt `VA` term from \(c\) | `05LUA` Table 1 integrated: `1.654E-12*T**3` | `0.1654E-12*T**2` |

See [`mf-volume.tdb`](../librecalphad_databases/mf-volume.tdb) for its
source tags and active parameter selections. This guide does not
select a replacement model or establish native pressure support.
The [unary C and Fe–C source inventory](carbon-molar-volume-sources.md)
traces the carbide citations and identifies sources for the missing
carbon and Fe–C solution volume records.
