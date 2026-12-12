# Fe–C joint assessment

## Required Gustafson benchmark

Include P. Gustafson, *A thermodynamic evaluation of the Fe–C system*,
Scand. J. Metall. **14** (1985), 259–267, in every future C–Fe fit review.
Pass the supplied `cfe_gus.tdb` as an explicit input, separate from the
fit seed. The supplied file is the NIMS transcription dated 2014-05-20
(Hashimoto, Abe and Sawada), SHA-256
`a218b44222fa6539f4443429007a931cc8cc9aa64c7a78a76916dcd3a3e54bad`.
Record the input filename, verified hash and calculation-engine versions
in the run provenance. Use the TDB directly and keep its predictions out
of the objective. Leave completed reports and their input selections intact.

- Compare the reloaded candidate, its parent and Gustafson against the same
  training and held-out observations with the same units, reference states,
  residual definitions and weights. Use atom fractions and normalize
  thermochemical properties to the stated mole basis. Evaluate activities
  in the observed phase using each database's own pure reference at the
  specified temperature and pressure.
- Match phase scopes explicitly. Gustafson calls the LC-steels phases
  `GRAPHITE_A9` and `CEMENTITE_D011` **`GRAPHITE`** and **`CEMENTITE`**,
  respectively; `BCC_A2`, `FCC_A1` and `LIQUID` have the same names.
  For phase-equilibrium fits, include the benchmark on each applicable
  diagram and Fe-rich detail pane, compare invariant temperatures and all
  phase compositions, and use the same reported endpoint coverage for
  solvi and liquid boundaries. Label unmatched phase scopes.
- Use 101325 Pa for atmospheric diagrams and endpoints. Preserve source
  pressures in the assessment. The supplied Gustafson TDB lacks molar-volume
  and compression terms, so its pressure-independent calculation is an
  atmospheric reference only; report volume and off-reference pressure
  comparisons as unavailable. Do not count unsupported cases as agreement.

For new activity selections, Smith's three 619 °C gas–assay pairs are
enabled in `ESPEI-datasets` as
`C-FE-ACR_C-BCC_A2-Smith1962-619C-fig-6-reduced.json`. Use the unary-graphite
activity adapter and constrain the sample to `BCC_A2`. Group the three
pairs as one source and exclude both dependent Smith saturation estimates
if using the pairs in the objective.

## Current focus: condensed phases

### Installed joint-013 and Fe–C molar volumes

[`LC-steels-thermo.xml`](../../LC-steels-thermo.xml) uses the selected
full-Lobo-weight joint-013 occupied-site energies. Both `BCC_A2` and
`FCC_A1` have `FE,VA` on the metal sublattice and `C,VA` on the interstitial
sublattice. The unary vacancy terms are retained; the carbon-bearing
vacancy endmembers use the same substitutional vacancy energy plus the
selected interstitial insertion energy. `CEMENTITE_D011` remains
stoichiometric Fe₃C. The `SUBG` liquid preserves both pure-liquid Gibbs
references and the selected atmospheric exchange. Include `VA` for its
spectator anion when constructing a pycalphad `Model`. Obtain liquid volume
from `∂GM/∂P` at the relaxed pair fractions; the SUBG model has no native `VM`.

| Volume assessment | Data used | Baseline → fitted RMSE (cm³/mol atoms) |
|---|---|---:|
| FCC single C insertion term | 44 Ridley–Stuart lattice-derived volumes | 0.4893 → 0.0121 |
| Liquid single Fe–C pair-exchange term | 106 Ogino and 6 Jimbo–Cramb density-derived volumes | 0.2238 → 0.0486 |
| Fe₃C thermal expansion | 31 Wood Fig. 3(a) points, 4.2–600 K | 0.02248 → 0.00085 |

The 47 independent Onink FCC states give an RMSE of 0.0268 cm³/mol atoms.
Whole-source liquid holdouts give 0.0540 (Jimbo–Cramb) and 0.0580 (Ogino);
the most dilute Ogino alloy does not improve. The Fe volume pairs remain
frozen. There is no fitted BCC carbon, graphite, or pure liquid-C volume
and no compression model. See the [density policy](../../../docs/molar-volume.md#comparing-with-the-original-observations)
and [local installation review](joint-013-live-installation/report.md) for
equations, applicable ranges, fixed-site and relaxed checks, and source hashes.

At 101325 Pa the vacancy-enabled model gives **1771.16490 K** and
**0.32139/0.69939/2.10693 at.% C** (δ/γ/liquid), about +1.01 K relative
to the occupied-metal joint-013 seed. The relaxed Fe-site vacancy
fractions at the tie are \(3.62\times10^{-5}\) in δ and
\(1.84\times10^{-4}\) in γ. Gustafson gives 1767.76007 K and
0.43072/0.79347/2.40661 at.% C. The volume additions leave the peritectic
and the three matched atmospheric diagrams unchanged within numerical
precision.

Replay in a fresh review directory, using the **prior** installed XML
from `646a933`, the selected bundle and the supplied Gustafson TDB:

```sh
fe=librecalphad_databases/LC-steels_validation/C-FE
git show 646a933:librecalphad_databases/LC-steels-thermo.xml > /path/to/prior.xml
diagram_styles=$(dirname "$(find "$fe/joint-011-pressure" -name diagrams.py | head -1)")
export PYTHONPATH="$PWD" PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$fe/stage_joint013.py" --prior /path/to/prior.xml \
  --selected "$fe/joint-013-lobo-weights-verified" --datasets ../ESPEI-datasets \
  --output /path/to/new-review
python "$fe/review_joint013_installation.py" --run /path/to/new-review \
  --gustafson /path/to/cfe_gus.tdb --diagram-styles "$diagram_styles"
```

### Working seed for Fe-rich high-temperature phase diagrams

Resume detached peritectic and δ-boundary work from the
[`joint-013` full-weight `VBBH` + `VBBS` export](joint-013-lobo-weights-verified/Fe-C-offset-slope-full.xml)
(SHA-256 `aa1b5c3aad1fd1baf636628a679ac59343f37c020b270db09f6d7870ef01357c`).
Use the pinned [`joint-011-pressure` export](joint-011-pressure/Fe-C.xml)
as the low-temperature ferrite and solvus control, and retain Gustafson
as the external benchmark. The `joint-014` offset fits are comparison
runs, not downstream seeds. This selection is for detached assessments.

The two-term `joint-013` fits are closer than the pinned or offset-only
arms to all four Buckley peritectic coordinates and improve the δ solidus
and liquidus. The peritectic spans 1770.05–1770.15 K across the four Lobo
weights, versus 1767.15 K evaluated. Use the full-weight arm to preserve
the existing activity weight: the zero-weight arm gains only 0.10 K and
less than 0.008 at.% C in any of the three peritectic compositions.
The selected arm predicts 1770.15 K and 0.329/0.717/2.156 at.% C in
δ/γ/liquid, compared with the pinned 1752.24 K and 0.882/1.169/3.392
at.% C. The [joint-013 report](joint-013-lobo-weights-verified/report.html)
gives the equations and matched phase diagrams.

The phase-diagram preference is specific to the high-temperature region.
The pinned export has the lower recorded score across the 166 reported
phase-boundary terms (185.38 versus 238.52 with the selected arm).
The selected arm also raises Hasebe graphite-solvus relative RMSE from
4.2% to 10.5% and the ferrite-side α/γ endpoint error from 1.9% to 16.1%.
When evaluated without refitting, the selected export lowers the Smith
619 °C RMSE from 1.93 to 1.41 wt ppm C, but raises the conditional
Darken–Ryba 700 °C mass-gain RMSE from 11.62 to 16.24 ppm. Keep those
checks alongside the high-temperature targets. Only the two affine
BCC insertion coefficients differ from the pinned XML; native
fixed-composition \(C_p\) is unchanged.

### Fixed joint-013 versus Gustafson diagrams

The [local benchmark report](joint-013-gustafson-benchmark/report.html) overlays
the selected export, the joint-011 control and Gustafson in the three common
condensed phase scopes at 101325 Pa. Each diagram includes peritectic/δ and
dilute α panes. The bundle includes matched invariants, endpoint and holdout
checks, and companion ferrite activity plots. The inputs are reloaded and
evaluated at fixed coefficients.

To regenerate, use a fresh output directory:

```sh
fe=librecalphad_databases/LC-steels_validation/C-FE
PYTHONPATH="$PWD" MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python "$fe/review_selected_seed.py" \
  --selected "$fe/joint-013-lobo-weights-verified" \
  --control "$fe/joint-011-pressure" --datasets ../ESPEI-datasets \
  --gustafson /path/to/cfe_gus.tdb \
  --output "$fe/joint-013-gustafson-benchmark" --workers 6
```

### ESPEI sampling check on the selected joint-013 fit

The [local sampling report](joint-013-mcmc/comparison/report.html) compares
the joint-013 seed with matched deterministic replays and the highest
retained draw from two independent ESPEI ensembles. The likelihood keeps
all 590 reported terms (including three grouped Swartz δ treatments)
and the original Lobo–Geiger weight. Only `VBBH` and `VBBS` vary. The
reloaded comparisons include joint-011, Gustafson and the same source
holdouts; the chains are sensitivity evidence under the stated objective.

Both deterministic starts recovered \(Q=332.80931175\). The highest
retained ESPEI draw gave \(Q=332.80958637\) and moved the peritectic by
only \(+0.0012\) K. The draw supplies no basis to replace the selected
joint-013 coefficients under this likelihood.

```sh
fe=librecalphad_databases/LC-steels_validation/C-FE
export PYTHONPATH="$PWD" PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$fe/sample_selected_seed.py" \
  --selected "$fe/joint-013-lobo-weights-verified" \
  --control "$fe/joint-011-pressure" --datasets ../ESPEI-datasets \
  --output "$fe/joint-013-mcmc" --workers 8
python "$fe/review_selected_mcmc.py" \
  --run "$fe/joint-013-mcmc" --datasets ../ESPEI-datasets \
  --gustafson /path/to/cfe_gus.tdb --workers 6
```

### Atmospheric energy refit

Use `fit_atmospheric.py` to compare `VBBS` free with `VBBS` and `VFCS`
free, starting from the pinned `joint-011-pressure` export. Both arms
preserve the Fe and graphite references, cementite heat capacity, liquid
exchange and volume terms. The two solid carbon insertion slopes are
affine in temperature and leave fixed-composition heat capacity unchanged.
The new Swartz δ activity block scores three treatments; the 89 α
specimens and two external-buffer solvus points are comparisons because
of shared calibration or paper-level evidence. The existing 40 solvus
holdouts and 12 Buckley same-source γ checks retain zero weight. The
archived Scheil and Ueda activity records retain their recorded pressures;
phase diagrams and composition endpoint solves use 101325 Pa.

From the repository root, using the recorded pycalphad environment:

```sh
fe=librecalphad_databases/LC-steels_validation/C-FE
PYTHONPATH="$PWD" MPLBACKEND=Agg python "$fe/fit_atmospheric.py" \
  --seed "$fe/joint-011-pressure" --datasets ../ESPEI-datasets \
  --output "$fe/joint-012-atmospheric"
```

Use a fresh output path for each run. The [local report](joint-012-atmospheric-review/report.html)
compares the reloaded XML exports, the peritectic and competing observables.
See [joint phase fitting](../../../docs/joint-phase-fitting.md) for
the shared workflow and interpretation of holdouts.

In `joint-012-atmospheric`, freeing just `VBBS` raises the peritectic
from 1752.24 to 1763.56 K and moves all three compositions toward
Buckley's evaluated tie. Releasing `VFCS` as well gives 1764.16 K with
slightly worse solvus holdouts. The Hasebe BCC–graphite tangent RMSE
rises from 335 to 893 J/mol atoms in both fits. Retain the pinned
baseline as the ferrite control; use the BCC-only arm to measure
peritectic sensitivity. No independent liquid-boundary holdout or
independent α-activity series was verified for this run.

### Lobo–Geiger activity weight sensitivity

From the repository root, use the same pinned `joint-011-pressure` seed
and a fresh output path:

```sh
fe=librecalphad_databases/LC-steels_validation/C-FE
PYTHONPATH="$PWD" MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python "$fe/fit_lobo_weights.py" \
  --seed "$fe/joint-011-pressure" --datasets ../ESPEI-datasets \
  --output "$fe/joint-013-lobo-weights-verified" --workers 6
```

The [local report](joint-013-lobo-weights-verified/report.html) compares
`VBBH` alone and `VBBH` with `VBBS` free. Each release uses 1×, 0.5×,
0.25× or zero of the original squared-objective contribution from the
29 Lobo–Geiger ferrite activity rows. Zero holds out the entire activity
source, and the multipliers are sensitivity settings. The two Lobo
gas-imposed saturation estimates and Smith’s 619 °C graphite estimate
are comparisons throughout. The three Swartz δ treatment terms keep
their original weights.

The pinned baseline gives the best ferrite solvi, and the Lobo sweep
does not justify changing the activity weight. Hasebe’s
four graphite-solvus points have 4.2% relative RMSE in the pinned
export, 5.3–5.8% with `VBBH` free and 10.5–10.6% with both coefficients
free. Halving the activity weight changes individual graphite-solvus
predictions by less than 0.4 wt ppm within either release and increases
the unweighted Lobo activity RMSE (1.601 to 1.625 kJ/mol C for `VBBH`;
0.858 to 0.869 kJ/mol C for both coefficients). The two-term release
moves Smith’s prediction from 36.03 to 36.55–36.64 wt ppm
(37.5 observed) and reduces the error on Lobo’s saturation points, but
overshoots Buckley’s evaluated peritectic temperature and undershoots
all three evaluated carbon compositions:

| Arm | Temperature (K) | δ (at.% C) | γ (at.% C) | Liquid (at.% C) |
| --- | ---: | ---: | ---: | ---: |
| Pinned | 1752.24 | 0.882 | 1.169 | 3.392 |
| `VBBH`, 1× | 1753.47 | 0.844 | 1.138 | 3.310 |
| `VBBH` + `VBBS`, 1× | 1770.15 | 0.329 | 0.717 | 2.156 |
| `VBBH` + `VBBS`, 0.5× | 1770.10 | 0.330 | 0.718 | 2.159 |
| Buckley, evaluated | 1767.15 | 0.500 | 0.750 | 2.470 |

With both coefficients free, most of the matched-score improvement
comes from the three Swartz δ treatments. Over the four weights,
Hasebe’s ferrite–cementite relative RMSE rises from 10.0% to
11.1–11.2%, and the ferrite side of the α/γ ties goes from 1.9% to
15.8–16.1%. The mapped graphite eutectoid shifts by less than 0.2 K.
The pair-restricted δ solidus and liquidus improve, the γ–liquid
endpoints are unchanged, and the 40 solvus holdouts stay near 0.2295
mol%-points RMSE. The liquid endpoints remain same-source or training
checks. One mapped trace just above the Fe-rich melting tip suggests a
δ branch. Direct equilibrium probes in that region returned only
liquid for every arm, so the trace is not evidence of a new phase field.

Prioritize an independent graphite- or gas-buffered comparison near
682–702 °C before changing the Lobo weight, and an independent δ tie
series before making another release of the shared BCC slope.

### Smith and Darken–Ryba ferrite comparison

`review_ferrite_sources.py` compares the pinned export and Gustafson on
Smith’s 619 °C gas–assay series and on the 12 conditional Darken–Ryba
700 °C mass-gain markers. The detached offset test releases only `VBBH`,
the common α/δ Gibbs insertion energy at 1050 K. Its constant shift at
fixed carbon fraction has no heat-capacity contribution. The matched fits
use the inherited rows, unchanged Lobo activity weights and three Swartz
δ treatment terms, with Smith held out or entered as one source term.
Darken–Ryba has zero objective weight in both fits.

Neither offset fit supersedes the pinned ferrite control. The Smith-fitted
offset lowers the grouped Swartz δ error but raises the Smith carbon RMSE
from 1.93 to 3.18 wt ppm and the Darken–Ryba mass-gain RMSE from 11.62
to 13.53 ppm. The peritectic moves
from 1752.24 to 1753.38 K; its δ/γ/liquid carbon compositions move from
0.882/1.169/3.392 to 0.846/1.140/3.316 at.% C. Gustafson is closer to
Buckley’s evaluated peritectic, but has larger errors on both new
ferrite series. The [local report](joint-014-ferrite-sources-final/report.html)
includes matched phase diagrams, endpoint and activity scores, and
post-XML checks. The new evidence does not justify freeing `VBBS` or
reopening heat capacities.

```sh
fe=librecalphad_databases/LC-steels_validation/C-FE
PYTHONPATH="$PWD" PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 \
  MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python "$fe/review_ferrite_sources.py" \
  --seed "$fe/joint-011-pressure" --datasets ../ESPEI-datasets \
  --gustafson /path/to/cfe_gus.tdb --output "$fe/joint-014-ferrite-sources-final" --workers 6
```

### Earlier condensed comparisons

- The detached `joint-007-delta` trial adds 11 δ liquidus and four δ solidus endpoints from [Buckley–Hume-Rothery (1960), Table I](https://archive.org/details/sim_iron-and-steel-institute-journal_1960-12_196_4/page/405/mode/1up) to the condensed MQM fit. It preserves unknown conjugate endpoints and the inherited source weights and holdouts. The deterministic refit slightly improves both branches and raises the peritectic by 0.44 K; the highest retained ESPEI draw worsens both branches and lowers it by 3.50 K. Retain the parent MQM for comparison while pursuing independent δ evidence. The local report records the phase diagrams, residuals and replay.
- The detached `joint-008-bcc-curvature` review replays the retained ESPEI likelihoods from `joint-007-delta`, then refits the same nine coefficients and 603 rows at each fixed BCC curvature. The endmember correction cancels the added insertion slope at infinite dilution for fixed coefficients. The report checks the three condensed scopes and the Fe-rich δ and α regions, with the same 40 whole-source holdouts and 12 same-source γ checks. See `report.html` for the comparison, equations, inputs and replay. From the database repository root, in the recorded scientific environment:

  ```sh
  fe=librecalphad_databases/LC-steels_validation/C-FE
  PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  PYTHONPATH="$PWD" python "$fe/review_bcc_curvature.py" \
    --parent "$fe/joint-007-delta" --output /path/to/new-run
  ```

- Zero curvature reproduces the δ-targeted TRF reference. The positive arm improves \(Q\) by 0.295 but lowers the peritectic by 0.195 K and predicts a carbon-rich `BCC_A2` field. The three eutectic separations are 17.95–18.00 K, against the withheld 3.50 K from Chicco–Thorpe heating arrests. Retain zero curvature as the reference for future comparisons.

### Fe Gibbs baseline and Fe-site vacancies

Use `joint-008-bcc-curvature/Fe-C-zero.xml` as the frozen control. The pinned
baseline swap uses the complete occupied BCC and FCC unary functions from the
[installed Fe fit](../FE/README.md#installed-vacancy-enabled-fe-gibbs-fit) and
the same affine correction to the embedded Fe `MQMG` endmember. It preserves
the carbon insertion and interaction terms, liquid exchange and coordination,
graphite, and cementite. The all-fixed review uses only reported observations
in its 587-term score. The 603-term historical audit additionally includes 16
ESPEI driving-force terms at unknown conjugate endpoints; their source
compositions stay null. The 40 whole-source holdouts and 12 same-source γ
checks have no objective weight.

At fixed binary coefficients and 101325 Pa, the reported-data score rises
from 238.696 to 241.375, while the whole-source composition RMSE falls from
0.2933 to 0.2295 mol%-points. The peritectic rises from 1750.973 to 1752.240 K;
the graphite/cementite eutectic separation falls from 17.977 to 5.568 K, closer
to the withheld Chicco–Thorpe separation of 3.50 K. The retained Chicco–Thorpe
1982 endpoints and Ruer–Goerens endpoints respond in opposite directions.

The generic XML integrity scanner groups the two inherited liquid `MQMX`
records under one identity. Their exchange exponents are `0 0 0 0` and
`0 1 0 0`, respectively; the review checks both complete records against
the control and records the scanner warning. The installed unary validation
catalog also includes GAS and other checks that do not apply to the detached
condensed binary. The review instead checks its own phase scopes and native
equilibrium endpoints on the reloaded XML.

The provisional vacancy closure uses `(FE,VA)₁:(C,VA)₃` for BCC and
`(FE,VA)₁:(C,VA)₁` for FCC. Write \(m=3\) or \(1\), \(u=y_{\mathrm{VA}}^{(0)}\),
and \(y=y_{\mathrm C}^{(1)}\). At fixed atom fraction \(x=x_\mathrm C\),
\(y=(1-u)x/[m(1-x)]\); divide formula energies by \((1-u)+my\).
Let \(A\) be the unary empty-lattice function, \(L_v=G_f-A\) the unary
Fe–vacancy interaction, and \(E_C=G_\mathrm{gr}+I_\phi\) the inherited
interstitial insertion contribution. Use \(G(\mathrm{VA:C})=A+mE_C\) and
apply \(L_v\) on both interstitial endpoints and the existing FCC interstitial
interaction on both Fe-site endpoints. The resulting formula energy is

\[
(1-u)G_\mathrm{Fe}^{\mathrm{occ}}+uA+myE_C+u(1-u)L_v+
L_\phi y(1-y)+RT[f(u)+mf(y)],\qquad
f(z)=z\ln z+(1-z)\ln(1-z).
\]

The closure recovers the pinned arm at \(u=0\) and the installed vacancy
physics at \(x=0\). It assumes no explicit carbon–vacancy binding; vacancy
relaxation can still change with carbon because the occupancies and
normalization change at fixed \(x\). A shift \(m\kappa\) to `VA:C` adds
\(xu\kappa\) J/mol atoms; probe both signs without treating illustrative
magnitudes as uncertainty bounds. The empty-lattice endmember is an energy
per formula term, not an isolated atomic state. This closure is for Fe-rich
sensitivity; unary Fe does not constrain `VA:C` or interactions involving
carbon, and the model must not be extrapolated as a carbon-only crystal.

The nominal closure raises the peritectic by 1.197 K to 1753.437 K. It
raises the graphite and cementite eutectics by 0.024 and 0.012 K, respectively;
both eutectoids move by less than 0.001 K. None of the three mapped scopes
shows a split composition set. At all 60 sampled temperature/composition
states, the exported Gibbs change evaluated at the analytical minimum agrees
within \(3.3\times10^{-11}\) J/mol atoms. The independent native equilibrium
comparison resolves 32 of these states under the \(u\ge10^{-6}\) check; the
remaining native results are retained as numerical diagnostics. The
\(\kappa=\pm50\) kJ/mol C probes are fixed-composition sensitivities, not
phase-diagram recalculations or uncertainty bounds. The nominal relaxation
does not close the remaining peritectic discrepancy. Keep the pinned transfer
as the comparison reference and treat the closure as provisional.

Local run artifacts: [pinned baseline review](joint-009-fe-baseline/report.html),
[transfer parity and provenance](joint-009-fe-baseline-transfer/transfer.json),
and [vacancy relaxation results](joint-010-fe-vacancies/results.json).

Replay from the database repository root into fresh output paths:

```sh
fe=librecalphad_databases/LC-steels_validation/C-FE
donor=librecalphad_databases/LC-steels-thermo.xml
export PYTHONPATH="$PWD" PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python "$fe/build_pinned_fe_xml.py" --parent "$fe/joint-008-bcc-curvature" \
  --donor "$donor" --output /path/to/transfer
python "$fe/review_fe_baseline.py" --parent "$fe/joint-008-bcc-curvature" \
  --candidate /path/to/transfer/Fe-C.xml --transfer /path/to/transfer --output /path/to/review
python "$fe/build_relaxed_fe_xml.py" --pinned /path/to/review/Fe-C.xml \
  --donor "$donor" --output /path/to/relaxed.xml
python "$fe/check_fe_vacancies.py" --pinned /path/to/review/Fe-C.xml \
  --relaxed /path/to/relaxed.xml --review /path/to/review > /path/to/vacancy-checks.json
```

### Molar volume and the pressure-aware objective

`fit_pressure.py` derives a new XML and objective from the hash-verified
`joint-009-fe-baseline`. It adds Lu et al.'s pressure-paper `V0`/`VA` pairs
to the pinned BCC and FCC Fe:VA endmembers. The MQM liquid uses the same
Fe volume in its Fe:VA `MQMG` energy because the installed MQM model
does not evaluate native volume records. The Fe₃C endmember uses
Schneider–Inden Table 3's `5.847e-6 m³/mol atoms` as a constant,
represented by `V0 = 2.3388e-5 m³/mol formula` on the 3:1 sublattices.
The source records and implementation conventions are in the
[volume guides](../../../docs/molar-volume.md) and
[carbide source inventory](../../../docs/carbon-molar-volume-sources.md).

The new terms use the native 101325 Pa energy reference and linear pressure
work. Activity and formation use the reference at each row's pressure;
the pure-liquid Fe term cancels for Fe activity. Retained phase boundaries,
composition endpoints and holdouts are at 101325 Pa, so they supply no
constraint on the new pressure terms. The fixed-coefficient replay retains
the same 587 reported-data terms and audits the 16 additional historical
terms separately. The [local derivative](joint-011-pressure/report.md)
contains the reloaded XML, source hashes, residuals and pressure probes.
At fixed coefficients the reported-data \(Q\) changes from 241.37452333
to 241.37454827. The largest shift across the 46 off-reference Scheil
FCC carbon-activity rows is 0.03891 J/mol C; the 21 Ueda Fe activity
rows are unchanged. The reloaded XML reproduces the reference-pressure
holdouts and the invariants in the graphite and cementite phase scopes.

From the database repository root, with the science environment and
`PYTHONPATH` as above:

```sh
python "$fe/fit_pressure.py" --parent "$fe/joint-009-fe-baseline" \
  --datasets ../ESPEI-datasets --output /path/to/new-pressure-replay
```

Add `--refit` to run a separate deterministic binary fit to the same
reported rows and weights. The output distinguishes `Fe-C.xml` (fixed
replay) and `Fe-C-refit.xml` (new fitted coefficients); the Fe and cementite
volume terms are fixed in both. A [separate verification run](joint-011-pressure-refit-check/report.md)
reduced the fitted score to 239.14913, while the whole-source endpoint
RMSE rose from 0.22949 to 0.24640 mol%-points. Retain the fixed replay as
the comparison baseline.

### Source follow-ups

- [ ] Resolve the [Adcock (1937) archive](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Adcock1937-delta-ferrite.md)'s Fig. A temperature conversion and specimen crosswalk. The raw Table II EMFs and approximate Table III limits are archived disabled. The [1962 JISI exchange](https://archive.org/details/sim_iron-and-steel-institute-journal_1962-02_200_2/page/142/mode/1up) remains access-restricted. Review independent δ–liquid and δ–austenite boundaries, the peritectic, and the α-ferrite holdouts together because both ferrite regions share `BCC_A2`.

## Deferred: oxygen-bearing liquid alloys

- [ ] Extend liquid model coverage to Fe–C–O and the full systems
  C–Co–Fe–O, C–Fe–Mo–O, C–Fe–O–W, C–Fe–O–V, C–Fe–Nb–O and C–Fe–O–Ta
  before converting the corresponding Suzuki (1970) assays. The
  [source handoff](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Suzuki1970-liquid-carbon-oxygen.md#conversion-after-liquid-model-coverage)
  gives the table and reference-heat candidates for relative `ACR_C`
  and `ACR_O`, the missing oxygen assays, and the Nb holds. Start with the
  Co series and verify the liquid phase and finite chemical potentials at
  both sample and reference compositions. The cited Fe–C–O, Ni, Cr and P
  summaries require their own primary data. None of these series is a
  binary Fe–C fit input.

## Deferred: vapor

- [ ] Revisit the atomic gas trial (`joint-006-gas`) after the condensed assessment. The unrestricted calculation selected a high-carbon `BCC_A2` phase plus gas at the isolated liquid–gas–graphite tangents at 1, 10, and 100 kPa. Recheck this extrapolation against the improved condensed models before using the calculated alloy vapor boundaries.
- [ ] Obtain independent absolute Fe partial pressures over Fe–C melts (Yavoiskii et al., 1971; [Svyazhin et al., 2016](https://doi.org/10.1007/s11015-016-0250-6)). Ueda's normalized effusion ratios are already counted once and do not anchor absolute pressures. The primary pressure evidence and overlap checks are tracked in the [C–Fe source checklist](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/future-sources/C-Fe.md#high-temperature-and-invariant-checks).
- [ ] Review species-resolved carbon-vapor evidence before extending the atomic model to carbon-rich vapor or interpreting graphite sublimation.
