# Unary Fe validation

## Retained evidence

[`fe-validation-evidence.tar.xz`](fe-validation-evidence.tar.xz) is the
Git-tracked evidence archive for unary Fe. It carries forward the latest
condensed fit and its checks, plus the earlier BCC, FCC, liquid, and Nave Fe I
gas installation evidence. The main vacancy-enabled fit is now
[installed](#installed-vacancy-enabled-fe-gibbs-fit); the other archived
variants remain comparisons.

From the database repository root, extract and verify the archive, then open
the reports in a browser:

```sh
fe=librecalphad_databases/LC-steels_validation/FE
evidence=$(mktemp -d)
tar -xJf "$fe/fe-validation-evidence.tar.xz" -C "$evidence"
(cd "$evidence" && shasum -a 256 -c SHA256SUMS)
```

`SHA256SUMS` covers every evidence file. The original reports, manifests,
and receipts retain their original bytes. The table paths are relative
to the extracted archive:

| Detached evidence | Standalone report |
| --- | --- |
| Frozen-\(C_p\) Gibbs fit, six source splits | `detached/gibbs-joint-006-fixed-cp/report.html` |
| Desai \(C_p\) parent and matched vacancy sensitivities | `detached/gibbs-joint-006-fixed-cp/inputs/desai-parent/report.html` |
| Independent Pattison–Willows drops | `detached/gibbs-joint-006-pattison-review/report.html` |
| Maier and Schaefer Doppler δ holdout | `detached/vacancies-doppler-002/report.html` |
| Fixed BCC vacancy control used by the Doppler review | `detached/vacancies-001/report.html` |

The Desai parent in the Gibbs bundle is the complete original bundle;
its separate loose copy was redundant. The full BCC control is kept because
the embedded Desai input contains only its manifest and CSVs, while Doppler
replay also needs the control XMLs and saved helper.

| Removed from the FE folder | Where its conclusions or lineage are recorded |
| --- | --- |
| `vacancies-joint-001`, `vacancies-joint-002-morris`, `vacancies-joint-003-melt`, `vacancies-joint-004-ferrier` | The [model-selection record](joint-vacancy-model-selection.md) and retained Desai report trace the progression from fixed liquid through the Morris drops, imposed melting, reciprocal Ferrier holdouts, and Desai A4 controls. Earlier driver revisions are `dc5be64`, `4582009`, `c465944`, and `e436499`. |
| `vacancies-doppler-001` | `vacancies-doppler-002` preserves the signal comparison and identifies the literature curves as shape proxies with no absolute occupancy. Their published activation energies use δ data, so their α-only response fits are not independent δ tests. |
| Five previous `*-installed-fit.tar.xz` files | The four historical installation evidence sets are consolidated below. The superseded empirical gas archive is available in Git at `ceb8ff4`, alongside the four original archives. |

Save new Fe Cp and Gibbs-energy candidate bundles in separate run directories.
For ongoing fitting, see the shared
[candidate retention policy](https://github.com/mfrichtl/librecalphad/blob/main/docs/candidate-fitting.md#candidate-artifact-retention)
for history limits, promotion, and dependencies.

## Frozen-Cp Gibbs-energy review

[`FE-fit-fixed-energy.py`](FE-fit-fixed-energy.py) verifies a complete
`vacancies-joint-005-desai` parent and freezes the matching vacancy-free BCC
and FCC Cp slopes in each of its six evaluated folds. It preserves the
occupied α reference at 298.15 K and the liquid Cp. The review reproduces
each parent objective before fitting the relative FCC Gibbs and entropy
offsets and the liquid enthalpy offset. The liquid entropy follows from
the imposed melt equality. The same phases and temperatures are reviewed
after unary XML export. See
[model selection](joint-vacancy-model-selection.md#frozen-cp-gibbs-energy-review)
for the comparisons and scope.

From the database repository root, with the archived environment versions
listed in the report, replay from the extracted inputs into fresh directories:

```sh
fit="$evidence/detached/gibbs-joint-006-fixed-cp"
pattison="$evidence/detached/gibbs-joint-006-pattison-review"
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
PYTHONPATH=. python "$fit/inputs/FE-fit-fixed-energy.py" \
  --parent "$fit/inputs/desai-parent" --output "$evidence/frozen-cp-replay"
PYTHONPATH=. python "$pattison/inputs/review.py" \
  --parent "$fit" --datasets "$pattison/inputs/datasets" \
  --output "$evidence/pattison-replay"
```

### Open issues and next evidence

1. **Liquid enthalpy versus fusion.** The main vacancy-free fit predicts 13.7005 kJ/mol Fe at
   the imposed 1809.15 K melt. Raising liquid enthalpy by 0.700 kJ/mol to match
   Vollmer worsens the Morris, Ferrier–Olette, and Schaefers liquid drop scores.
   Reciprocal Morris/Ferrier holdouts give 347/525 J/mol Fe liquid RMSE,
   respectively; Schaefers gives 550 J/mol Fe in the main fit. The 34
   independent Pattison–Willows drops have original ITS-48 temperatures and
   a 273.15 K α reference. Their γ/δ/liquid RMSEs are 1.140/1.154/0.586
   kJ/mol Fe, all positively biased. Their same-drop fusion reduction gives
   15.302 kJ/mol Fe versus 13.691 from the model at 1806.15 K; the reduction
   is not independent of their drops. Separately, the main reloaded XML gives
   a phase-constrained 13.7064 kJ/mol Fe at 1811 K and nominal 101325 Pa,
   within [Kawamoto et al.](https://doi.org/10.2355/isijinternational.ISIJINT-2024-053)'s
   indirect \(12.7\pm2.2\) kJ/mol (coverage factor 2). The validated
   `FE-LEVITATION_FUSION_DH_Kawamoto2024-table-2.json` record
   (ESPEI-datasets `cb5bdb8`) borrows liquid Cp and adopts 1811 K; it is
   neither a new heat-capacity observation nor a new melt anchor. Recover
   Treverton–Margrave and reconcile the related reports, Barth's temperature
   origin, and the 1959/1962 Ferrier lineage. Verify Sugie's liquid Cp
   measurement range before assigning more weight to the indirect fusion
   estimate. Test residual slopes across independent drop series before
   releasing a liquid Cp term.
2. **Solid transition heats and source overlap.** The main vacancy-free fit yields
   A3 at 1183.598 K / 953.8 J/mol Fe and A4 at 1666.349 K / 806.4 J/mol Fe.
   The 1667 K / 850 ± 80 J/mol Fe Desai selection partly shares Braun
   evidence; Sale–Normanton's quoted 765 ± 22 J/mol Fe is a sensitivity.
   The two pulse publications also share a melting plateau. Recover the
   Dench–Kubaschewski and Sale–Normanton primary pages and resolve the pulse
   run crosswalk before changing either anchor. The FCC enthalpy offset moves
   the two latent heats in opposite directions. Reopen a solid Cp shape only
   if independent data show a consistent temperature-dependent discrepancy.
3. **Vacancy identifiability.** Central vacancies lower the in-sample score
   in just two of six frozen-Cp folds. Separately fitted detector responses
   absorb the vacancy scale in the Doppler comparison; α-only response fits
   extrapolate poorly to δ. The BCC formation enthalpy is not a δ-only
   measurement, the FCC proxy is conditional, and neither total formation
   entropy nor absolute Fe capture is calibrated. Keep the entropy grid
   and alternative empty-lattice case as sensitivities. Seek phase-specific
   defect and capture evidence before adding a vacancy-dependent magnetic term.

The [Fe source checklist](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/future-sources/Fe.md)
and [solid calorimetry crosswalk](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Fe-solid-calorimetry-crosswalk.md)
track source access, temperature/reference conventions, and shared evidence.
The condensed fit has no alloy validation or third-law calibration.

## Detached BCC Fe-site vacancy trial

[`FE-review-vacancies.py`](FE-review-vacancies.py) adds explicit Fe-site
vacancies in a disposable `(Fe,Va)₁:(Va)₃` CEF. It uses the two isolated
formation-enthalpy limits from the validated
`ESPEI-datasets/datasets/1-unary/Fe/evaluated/FE-VACANCY_FORMATION_H-BCC_A2-DeSchepper1983-table-III.json`
record. The supplied LC-steels unary BCC Gibbs energy is preserved at full
Fe occupancy, including its Einstein and Xiong terms. A positive
empty-lattice energy and one CEF interaction reproduce the dilute defect
formation energy and penalize near-empty states. A cubic correction to
formation Gibbs energy connects the ordered and paramagnetic enthalpy limits
with continuous first and second derivatives at the seed Curie temperature.
This interpolation is phenomenological; it does not use a fitted
magnetization curve. Three assumed paramagnetic formation entropies (0, 1.5,
and 3 times \(R\)) test sensitivity. No calibration or optimization is
performed.

From the repository root, with the database package and assessment
dependencies available in the environment:

```sh
fe=librecalphad_databases/LC-steels_validation/FE
data=../ESPEI-datasets/datasets/1-unary/Fe/evaluated
PYTHONPATH=. python "$fe/FE-review-vacancies.py" \
  --seed librecalphad_databases/LC-steels-thermo.xml \
  --enthalpies "$data/FE-VACANCY_FORMATION_H-BCC_A2-DeSchepper1983-table-III.json" \
  --output "$fe/vacancies-001"
```

Choose a fresh output directory. The standalone report documents equations,
1-bar unary crossings and relaxed thermochemistry over 300–1900 K, native
XML checks, hashes and replay. The exported BCC Gibbs term embeds the
fixed occupied magnetic and vibrational energy; the trial does not model
magnetic properties as a function of vacancy occupancy. The paramagnetic
α-Fe anchor is extrapolated into δ-Fe, and relaxed BCC heat capacity may
include effects already implicit in the seed. The outputs are review
candidates for unary Fe only, with no carbon coupling or binary refit.

### Doppler-wing validation

[`FE-check-vacancy-doppler.py`](FE-check-vacancy-doppler.py) reuses the three
fixed trial XMLs from `vacancies-001` and reads the phase-resolved Maier and
Schaefer observation records from an explicit Fe dataset directory. It fits
only a separate detector response for each instrument and compares fits with
and without the measured δ branch. The literature activation shapes are
comparisons, not additional thermodynamic fits. Holding δ out of a response
fit does not remove δ evidence from the published activation enthalpy.

```sh
doppler="$evidence/detached/vacancies-doppler-002"
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=. python "$doppler/FE-check-vacancy-doppler.py" \
  --parent "$evidence/detached/vacancies-001" \
  --datasets "$doppler/source-json" \
  --output "$evidence/doppler-replay"
```

Use a trusted parent bundle: the command verifies the selected parent hashes
and executes its saved vacancy helper. Use a fresh output directory. The
standalone HTML and CSV give the α and δ residuals and distinguish in-sample
fits from the δ holdout. The comparison checks the Doppler signal conditional
on the trapping model. It cannot identify absolute vacancy fractions or
formation entropy without a separate capture calibration, and supplies no
heat-capacity or binary Fe–C constraint.

### Matched BCC/FCC refit

[`FE-fit-joint-vacancies.py`](FE-fit-joint-vacancies.py) compares an occupied
host refit with fixed-host and joint explicit Fe-site vacancies. See the
[model and source selection](joint-vacancy-model-selection.md). Both
solid branches use a common α-Fe reference. The main fold withholds all
Braun calorimetry from the objective; the reverse fold withholds both
Cezairliyan–McClure specimens and uses Braun γ/δ archival Cp as sensitivity.
The fixed-liquid controls, including the BCC-shape-fixed comparison,
leave melting as a check.

```sh
bundle="$evidence/detached/gibbs-joint-006-fixed-cp/inputs/desai-parent"
PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 PYTHONPATH=. python "$bundle/inputs/FE-fit-joint-vacancies.py" \
  --datasets "$bundle/inputs/datasets" --seed "$bundle/inputs/seed.xml" \
  --control "$bundle/inputs/control" \
  --include-morris --constrain-melt --include-ferrier --desai \
  --output "$evidence/desai-replay"
```

Choose a fresh output directory. The replay uses the verified snapshot of
the `vacancies-001` control. The run writes a standalone HTML report,
observation-level residuals, paired ESPEI traces, detached XML checks, and
hashes. The input snapshot contains the files needed for replay. The XML
candidates are for unary Fe review only.

`--include-morris` fits the five δ and fourteen liquid Table 2 enthalpy
drops on their common 298 K α-Fe reference. Each high-temperature Cp
split is rerun with both Morris branches held out as one acquisition.
`--constrain-melt` adds matched arms that fit a liquid enthalpy offset
and derive its entropy offset from relaxed δ–liquid Gibbs equality at
the Benz–Elliott adopted 1809.15 K. This preserves liquid Cp. When Morris
is held out, the liquid enthalpy offset stays zero because no training
rows identify it. Compare both branch enthalpies, stable δ coverage and
fusion heat with the fixed-liquid controls. The independent Schaefers
liquid drops are comparison-only, including their undercooled points.
Omit `--constrain-melt` for
the fixed-liquid Morris refit, or both flags for the original source selection.

## Installed vacancy-enabled Fe Gibbs fit

[`LC-steels-thermo.xml`](../../LC-steels-thermo.xml) uses
`detached/gibbs-joint-006-fixed-cp/braun-holdout-evaluated/vacancies-trf.xml`
from archive revision `990d0e5`. The selected XML has SHA-256
`bcc0df21680d65d9858f2968f890759ac4a2c8f921d956bc24e8d3e94cf650d6`.
Its Desai seed is byte-identical to the prior live XML from `b4c4a32`
(`0d2ebe407e12d9610b13a0ed47930895b0bfe6b03d164828009ffefeb5f0d01a`).
The companion registry and plugin are recorded in
[`librecalphad-refstates`](https://github.com/mfrichtl/librecalphad-refstates)
commit `e73293ef202494c17cf80ccdeaa921dac0c2d298`.
The TRF fit converged at \(Q=6.31304412943\) with no active bounds; no
optimization was performed for installation.

The sublattices are `(FE,VA)₁:(VA)₃` for BCC and `(FE,VA)₁:(VA)₁` for FCC.
`GHSERFE` (through `GBCCFE`) and `GFCCFE` carry the archived complete occupied
Gibbs functions, including corrected Xiong magnetism; the old solid native
parameters and magnetic hints are removed to avoid double counting. The
occupied fit adds \(-k_\phi(T-298.15\,\mathrm K)^2/(2\cdot1500\,\mathrm K)\)
to the seed Gibbs energy, with the Desai-matched slopes fixed at
−0.5846388000535442 (BCC) and −0.3850493353992742 (FCC) J/(mol·K).
FCC also adds \(b_G-b_S(T-1400\,\mathrm K)\), with fitted
\(b_G=84.61405595470033\) J/mol and \(b_S=-0.15161208177344251\) J/(mol·K).
The occupied α reference at 298.15 K and the 1811 K solid-model breakpoint
are preserved.

The archived empty-lattice energy is \(A=250000\) J/mol sites in each solid,
with order-zero interaction \(L=G_f-A\). For the fixed central vacancy
model, \(G_f=H_f-1.5RT\) with \(H_f=172708.744501\) J/mol (BCC) and
148587.411470 J/mol (FCC). Below \(T_C=1042.28732444\) K the BCC \(G_f\)
also includes \(20261.919746(1-T/T_C)^3\) J/mol. The entropy \(S_f/R=1.5\)
is assumed. The predicted relaxed Fe-site vacancy fractions are 31.355 ppm
in BCC at 1750 K and 7.986 ppm in FCC at 1350 K.

`GLIQFE` and `GGASFE` both receive \(\Delta H-T\Delta S\), where
\(\Delta H=-727.3741062036597\) J/mol and
\(\Delta S=-0.6482366369785901\) J/(mol·K). This transfers the fitted liquid
enthalpy and melt-constrained entropy correction and preserves the existing
Fe vaporization anchors. It leaves both heat capacities, the liquid native
parameters, and the 846-level gas partition sum fixed. The compound-energy
transfer leaves carbon records and SER metadata unchanged.

| Fe transition | Temperature (K) | Enthalpy change (kJ/mol Fe) |
| --- | ---: | ---: |
| α BCC → γ FCC | 1183.559653 | 0.951427 |
| γ FCC → δ BCC | 1666.298126 | 0.797500 |
| δ BCC → liquid (imposed temperature) | 1809.150000 | 13.692543 |
| Liquid → gas (preserved JANAF anchors) | 3133.345000 | 349.585000 |

The condensed transitions use 100000 Pa; the vaporization checks use
101325 Pa as in the original gas installation. The integrity scan passes,
and all 24 [catalog checks](../../../validation/lc-steels.json) pass both
with and without prior-XML impact selection. The new condensed catalog rows
use fixed site fractions from the relaxed model; vacancy minimization was
checked separately.

Fresh ESPEI 0.9.1 generation with pycalphad `0.12.0+twostate.981af50` and
pycalphad-xml `0.1.1` reproduced the four occupied Fe endmembers using a
[disposable seed](../../../docs/unary-reference-state-export.md#complete-occupied-gibbs-intervals-for-fe-solids).
The staged solids match the selected XML in G/H/S/Cp, including both sides
of their magnetic and 1811 K breakpoints. The regenerated solid XML
round-trip differed by at most \(4.8\times10^{-7}\) J/mol in G/H and
\(2\times10^{-13}\) J/(mol·K) in S/Cp on the tested temperature and site
fraction grid. Separate minimization reproduced the condensed transitions
and vacancy fractions. The detached C–Fe MQM zero-curvature assessment
retains its prior unary baseline for a matched comparison with frozen
binary coefficients. Its `Fe-C-zero.xml` is in the `joint-008-bcc-curvature`
input bundle nested under the pressure control in the
[C–Fe archive](../C-FE/README.md#retained-evidence-and-replay).

### Installed Fe molar volume

The unary Fe Gibbs fit did not use molar volume. `LC-steels-thermo.xml`
now adds Lu, Selleby and Sundman's pressure-paper `V0`/`VA` pairs to
occupied BCC `FE:VA`, FCC `FE:VA` and liquid `FE`, leaving the fitted
Gibbs coefficients unchanged. The [molar-volume review](molar-volume-review.md)
links the three exact source records and documents the pressure comparison.
The [joint-013 SUBG liquid](../C-FE/README.md#installed-joint-013-and-fec-molar-volumes)
evaluates the same pure-liquid Fe volume through the pressure derivative
of its `MQMG` endmember.
No `VC` or `VK` is installed: the active engine provides linear pressure
work and no magnetic volume or compression for these records.

The new energy is \(\Delta G_M=(P-101325)V_M(T)\), with \(P\) in Pa and
\(V_M\) in m³/mol atoms. The pressure paper's reference is 100000 Pa;
the installed pressure work uses the engine's 101325 Pa reference. The
catalog retains the archived enthalpy, entropy and crossing anchors at
101325 Pa, where the correction vanishes. At 100000 Pa it also checks
those same states against the archived values plus the analytical
corrections \(\Delta H_M=(P-101325)(V_M-T\,dV_M/dT)\) and
\(\Delta S_M=-(P-101325)dV_M/dT\). The archived crossing temperatures
are probes in the 1-bar checks; the corrected Gibbs differences there
need not be zero.

## Historical Fe installation evidence

The archive preserves the original review and receipt paths for the earlier
installation pairs:

| Phase | Earlier Cp / Gibbs pair | Standalone review (relative to extracted archive) |
| --- | --- | --- |
| BCC | `fe-bcc-003` / `fe-bcc-thermo-004` | `installed/bcc/fe-bcc-assessment/report.html` |
| FCC | `cp` in `fe-fcc-bendick-high-sensitivity-001` / its corrected Gibbs stage | `installed/fcc/fe-fcc-assessment/report.html` |
| Liquid | `cp-001` / `gibbs-001` | `installed/liquid/fe-liquid/gibbs-001/report.html` |
| Gas | `cp-004` / `gibbs-002` | `installed/gas/fe-gas/gibbs-002/report.html` |

### Magnetic convention of the installed fits

| Earlier installation | Xiong convention used |
| --- | --- |
| `BCC_A2` (`fe-bcc-003` / `fe-bcc-thermo-004`) | **Previous**: Xiong as implemented in pycalphad 0.11.2 |
| `FCC_A1` (`fe-fcc-bendick-high-sensitivity-001`) | **Previous**: Xiong as implemented in pycalphad 0.11.2, even though the magnetic coefficients were fixed |
| `LIQUID` (`cp-001` / `gibbs-001`) | **Previous**: Xiong as implemented in pycalphad 0.11.2 |
| `GAS` (`cp-004` / `gibbs-002`) | No Xiong term; its Gibbs calibration used the installed liquid as the comparator |

The previous convention placed the low-temperature \(\tau^{21}/1617\) term
outside the \(0.63570895(1/p-1)\) multiplier. **New fits use the corrected
Xiong equation**, with that term inside the multiplier and zero magnetic
contribution for non-positive moments. See the
[equations and engine requirement](../../../docs/unary-reference-state-export.md#magnetic-cp-and-ghs-convention).
Use the recorded software and archived XML for historical replay. The
current solids embed the corrected convention from the selected fit. The
liquid retains its native parameters; use the engine recorded for the
current installation to reproduce its thermodynamics.

### Replay limitations

Paths below are relative to each `installed/<phase>/` directory.
Historical labels and references describe the stages as originally reviewed.

- **BCC:** `fe-bcc-assessment/index.md` maps the selected pair and receipt.
  The selected Cp candidate did not converge; its export, reference, and
  thermochemical discrepancies remain in the all-phase review. The
  `inventory.json` records the old `candidate-results/` paths and external
  dependencies, which were not moved. For a replay that expects the old
  workspace layout, place `fe-bcc-assessment/` under
  `librecalphad/libreCalphad/databases/LC-steels_validation/FE` at the
  recorded pre-split revision within a scratch workspace. Use the
  `compatibility_symlinks` map to recreate the `candidate-results/` aliases
  there and supply the recorded external inputs.
- **FCC:** The selected fit, detached preview, final review, and installation
  receipt retain their workspace-relative paths. The retained members and
  selected manifest paths are listed in `fe-fcc-assessment/installed-evidence.json`.
  The selected fit still contains its frozen control manifests and comparison
  results, but the old control runs themselves are gone, so the original refit
  cannot be replayed from this archive alone.
- **Liquid:** `fe-liquid/installed-evidence.json` lists retained member hashes
  and the 17 omitted files from the failed native export. The original baseline
  manifest is preserved byte-for-byte under `fe-liquid/provenance/`, not
  presented as a complete baseline. The saved liquid Gibbs replay requires
  that complete original baseline and will not run from the pruned archive.
  The successful native export, installed Cp/Gibbs pair, reviews, and receipt
  are intact.
- **Gas:** The Nave replay below uses its own frozen inputs, including the
  pre-installation empirical gas comparator and the fixed-temperature,
  fixed-pressure coexistence targets. The empirical fit bundle itself is
  superseded. The neutral partition sum does not validate real alloy vapor.

## Earlier FCC Fe assessment

The earlier `FCC_A1` `FE:VA` fit is recorded in LC-steels commit `29db7dc`,
with the matching `FE-FCC_A1` registry entry in `librecalphad-refstates` commit
`9a964b4`. The basis is per mole of Fe atoms, excluding vacancies, with no
site-ratio conversion. The installed fit used the
[previous Xiong convention](#magnetic-convention-of-the-installed-fits).

- **Cp data selection.** Exclude eleven Bendick (1982) Cp rows from 1184 through
  1665 K (inclusive), plus the three highest-temperature rows at 1700, 1750, and
  1807 K. All 14 original pairs are recorded in the source dataset's `comments`
  in ESPEI-datasets (`31c4cf9`, then `8e09677`). The other 26 Bendick rows,
  including the 0 K constraint, remain active. The Bendick interphase data and
  both Gibbs transition anchors were not removed. The first exclusion improved
  the match to retained Cp data and the non-anchor Orr Gibbs comparisons.
- **Cp model.** Use the selected bounded, scaled TRF fit, with seven free
  coefficients across the Einstein, symbolic, two-state, and melt terms. Keep
  the FCC Xiong parameters fixed (`p=0.25`, `beta=0.7`, `Tn=67 K`) and the
  fitted recipe's melt temperature at 1811 K. The selected fit converged in
  88 model evaluations, using 84 supplied rows (including the 0 K constraint)
  and 11 synthetic melt targets. The linear two-state Gibbs difference, `a+b*T`,
  stays solely in native `GD`. A bounded quadratic extension gave no meaningful
  gain when the other Cp terms and the synthetic targets were held fixed.
- **Gibbs calibration.** Freeze the Cp coefficients and fit only
  `ΔG = ΔH − TΔS`, using the two equally weighted Orr–Chipman
  `G_FCC − G_BCC = 0` anchors at 1184 and 1665 K and the installed BCC
  comparator. The zero-offset FCC model received `ΔH = −1875.2517 J/mol Fe` and
  `ΔS = +6.822982 J/(mol Fe·K)`. Other thermochemical rows were comparisons,
  not calibration targets. The reverse-transition enthalpy is scored at the
  supplied 1667 K pending source verification.
- **Trade-off and export.** Compared with the eleven-exclusion fit on the same
  55 stable-interval Cp rows, omitting the three hottest points lowered fitter
  Cp RMSE from 0.941 to 0.712 J/(mol Fe·K), but increased non-anchor Orr Gibbs
  RMSE from 39.7 to 61.1 J/mol Fe and worsened agreement with the three
  held-out points. The unchanged synthetic-target rule also raised four
  near-melt targets when the hottest retained observation changed.
  Fresh LCRefState generation and XML reload reproduced both crossings; BCC,
  liquid, and gas were unchanged on the 2,407-temperature unary validation grid.
  The installed FCC phase hint is `p=0.25`; the BCC hint (`p=0.37`), the input
  XML and SER metadata were left untouched. The fitter/XML Cp gap remains
  +0.71 J/(mol Fe·K) at 1811 K and +0.92 just above it (1811.001 K). This is
  separate from experimental residuals; it does not resolve melt continuity or
  establish alloy behavior.

See the FCC archive above for the standalone review against the LC-steels seed.
Its preview label describes the pre-installation review, not the current
installation status.

## BCC candidate-fit driver

The BCC archive above contains the standalone all-phase review, selected
pair, calibration reports, and installation receipt. Older BCC runs and the
benchmark were not moved. The installed pair used the
[previous Xiong convention](#magnetic-convention-of-the-installed-fits);
the driver now uses the corrected equation through LibreCalphad.

From the repository root, with the package installed:

```sh
python3 librecalphad_databases/LC-steels_validation/FE/FE-fit-bcc.py \
  --datasets /path/to/ESPEI-datasets/datasets \
  --models /path/to/FE-params.json \
  --output-dir librecalphad_databases/LC-steels_validation/FE/fe-bcc-001
```

All three paths are required. Relative paths use the current working directory;
there are no implicit YAML/package-resource inputs. The output directory must be
new, with an existing parent. This command selects active `BCC_A2`, `[FE, VA]`,
`CPM` dataset JSON and uses only the `BCC_A2` model configuration. If Xiong is
configured, `p` must already be fixed at `0.37`; conflicting inputs are rejected,
not silently changed. A missing magnetic/melt model is not inserted automatically.

The workflow is **select → fit candidate → save review bundle → stop**. Plots,
residuals, optimizer/fit-quality diagnostics, provenance, and a Markdown report go
only into the requested candidate directory. It does not update `FE-params.json`,
`_fitted_params.json`, `_fit_diagnostics.json`, existing plots, registries, SER data,
or databases. Inspect `report.md` even when the optimizer reports convergence.

New candidate bundles also contain `report.html`: a standalone version with the
same diagnostic scope and all three plots embedded. The BCC and FCC candidate
drivers print both report paths. Neither format implies scientific acceptance;
completed older bundles remain unchanged.

Exit status is 0 for converged or valid all-fixed candidates, 1 for saved
non-converged/invalid candidates, and 2 for input/operational errors. A failed save
can leave an explicitly incomplete directory; retry in a new directory.

The narrow JSON reader does not import ESPEI or discover reference plugins. It
validates one-pressure, one-manual-endmember `FE:VA` CPM arrays and converts numeric
fields to floats without unit/site-ratio normalization. The default measurement
basis is explicitly **as supplied, not independently verified**; override the
declaration with `--normalization-basis` when appropriate. For input contracts,
bundle contents, diagnostics/plot limitations, completion rules, and the staged
workflow, see the shared [candidate-fit guide](../../../docs/fe-candidate-driver.md).

## BCC thermochemical export/review trial

Before fitting H/S offsets, follow the [combined pre-calibration review](../../../docs/thermochemical-trials.md#combined-pre-calibration-review):
review fitted-versus-exported Cp and experimental comparisons together on one
disposable BCC baseline. Keep the measurements and export comparisons distinct
in the report. The command below is for the later calibration trial; it does
not stop for an intermediate review.

`FE-review-bcc.py` consumes a completed Cp candidate and explicit registry, SER,
plugin-source, seed, model, and dataset paths. It generates disposable baseline
and offset-corrected databases through LCRefState, fits H/S constants jointly from
all supported BCC GM/HM/SM observations, and evaluates DH/DS temperature increments
as offset-insensitive diagnostics. Experimental CPM/energy/entropy comparisons,
residuals/parity, Cp export fidelity, and XML round-trip evidence stay separate.
The review summary is `report.html`, with embedded plots for standalone offline
viewing; the bundle also retains the individual PNG files.

The command requires declared residual scales/reference conventions and a review
reason; a non-converged candidate needs explicit acknowledgment. It does not change
Cp coefficients, SER metadata, phase hints, live registries, or live databases.
The confirmed Fe assessment basis is per mole of Fe atoms: J/mol Fe for G and H,
and J/(mol Fe K) for S and Cp. VA is not counted, and no site-ratio conversion is
needed. See the [ESPEI-datasets units TODO](../../../docs/thermochemical-trials.md#todo-add-units-and-conversions-for-espei-datasets)
for future source-unit metadata and conversions.

The current BCC tables contain DH rather than HM. GM, HM, and SM are intended
for comparison on a declared absolute reference, but verify the original table
quantity before using a row as an offset anchor. In particular, Hultgren's BCC
`GM` values numerically match `(H - H298.15) - T*S`; the output label alone does
not establish how to compare them with model G.

The intended convention for plain `DG`, `DH`, and `DS` in a single-phase
directory is a same-phase increment from 298.15 K. Verify the source before
applying that convention. In particular, [Orr and Chipman, Table I](https://escholarship.org/uc/item/54h8q7r6)
references **all** phases to α-Fe (BCC) at 298 K: the FCC `HM` values represent
`H_FCC(T) - H_BCC(298 K)`, and the FCC `DS` values represent
`S_FCC(T) - S_BCC(298 K)`, not `S_FCC(T) - S_FCC(298 K)`. A separately declared
comparison must use that BCC reference. The output label alone does not determine
offset sensitivity.

Phase-qualified interphase outputs such as `DG-BCC_A2-FCC_A1` compare phases at
the same temperature; verify the source direction. Orr and Chipman, Table III,
reports the FCC-to-BCC transition at 1665 K, but the corresponding `DH` dataset
lists 1667 K; retain and flag the discrepancy until checked against the final
publication. The current unary trial supports same-phase `DH` and `DS`, but not
`DG`, interphase differences, or single-phase tables referenced to another phase
at a fixed temperature.

For the complete invocation, output contract, and limitations, see the shared
[thermochemical trial guide](../../../docs/thermochemical-trials.md).

After calibration, use one [all-phase energy review report](../../../docs/endmember-implementation.md#combined-all-phase-energy-review)
for BCC, FCC, liquid, and gas. Include shared `GHSERFE` effects, all available
single-phase and interphase thermochemical comparisons, and their experimental
residuals. List missing or unmapped comparisons explicitly. This is a read-only
review, not another fit or implementation.

The separately authorized [implementation step](../../../docs/endmember-implementation.md)
uses `plan_unary_trial_implementation` / `run_unary_trial_implementation` to place
the selected BCC stage in a full-database **review copy**. BCC Fe is an isolated
test case for an endmember-generic transfer API, not a live promotion command.
The historical non-converged candidate and known Cp/reference discrepancies still
require review; nothing in the staged trial grants installation approval.

## Liquid Fe assessment

In the liquid archive, start with `fe-liquid/index.md` or open
`fe-liquid/cp-001/report.html` for the initial Cp comparison. The first run
uses the `LIQUID` recipe in `FE-params.json`
with Xiong `p=0.25` fixed. It retains all 38 active unary liquid Fe Cp rows
on the per-mole-of-Fe basis, including those below 1811 K, and adds no
synthetic targets.

The [fit-only candidate workflow](../../../docs/fe-candidate-driver.md)
saves the optimizer diagnostics and frozen inputs separately from the live
model. The initial Cp comparison uses the pre-installation XML (`p=0.28`),
not an export of the candidate.

The archived liquid energy review is at
`fe-liquid/energy-baseline-001/report.html`. It uses `p=0.25` only in a
disposable unary copy and checks native/LCRefState Cp parity before calibration.
The provisional affine fit in `fe-liquid/gibbs-001/report.html` holds Cp
and the installed BCC/FCC models fixed. Its anchors are the
[NIST-JANAF Fe melting rows](https://janaf.nist.gov/tables/Fe-007.html):
liquid–BCC Gibbs equality and a fusion enthalpy of 13.807 kJ/mol Fe at
1809 K. The 1811 K solid-model cutoff is unchanged and is not an additional
fit target.

The original installation of `cp-001` and `gibbs-001` in
`LC-steels-thermo.xml` used the
[previous Xiong convention](#magnetic-convention-of-the-installed-fits).
The approved change replaces `GLIQFE` and native Fe
`GD`, sets the LIQUID phase hint to `p=0.25`, and updates only `FE-LIQUID`
in the companion registry. The two-state term stays solely in native `GD`.
`LC-steels-input.xml`, SER metadata, and other phases are unchanged.
Fresh ESPEI generation reproduced the 1809 K crossing and preserved the
FCC–BCC crossings at 1184 K and 1665 K. Boiling and alloy behavior were not
validated. The receipt and before/after copies are archived under
`fe-liquid/installation-001/`.

## Gas Fe assessment

### Installed neutral Fe I partition sum

The selected pair is `fe-gas/cp-004` and `fe-gas/gibbs-002`
(846 levels from [Nave et al. (1994), Table 1](https://doi.org/10.1086/192079)).
The live [`LC-steels-thermo.xml`](../../LC-steels-thermo.xml) uses the
neutral Fe electronic partition sum in `GGASFE` and has no native `GD`
on GAS. The companion LCRefState registry carries the same fixed
partition and affine offsets under `FE-GAS`. The original gas installation
left the rest of the database and the generation seed unchanged.

The original Gibbs calibration used \(H_0=409357.2345795241\) J/mol Fe and
\(S_0=159.35813337964555\) J/(mol Fe·K). With the
[liquid and gas shift](#installed-vacancy-enabled-fe-gibbs-fit), the installed
gas offsets are \(H_0=408629.8604733204\) J/mol Fe and
\(S_0=158.70989674266696\) J/(mol Fe·K). The installed model still reproduces the
[JANAF Fe-003](https://janaf.nist.gov/tables/Fe-003.html) anchors at 3133.345 K and
349.585 kJ/mol Fe at the fixed review pressure of 101325 Pa, using the
1-bar anchors without pressure conversion. No pressure term or adjustable
Cp parameter is used. Cp RMSE is 0.00965 J/(mol Fe·K) against Hultgren at
298.15–3200 K. At 6000 K the model gives 38.217 J/(mol Fe·K) versus
39.853 in JANAF.

The `installed/gas/` directory of the [evidence archive](#retained-evidence)
contains:

- `fe-gas/cp-004/`: fixed-level Cp review and Handbook comparison.
- `fe-gas/gibbs-002/`: affine calibration, replay, and reviewed XML and registry.
- `fe-gas/level-review-001/`: Peterson–Kurucz sensitivity supporting the
  decision to keep the selected Nave inventory unchanged.
- `fe-gas/installation-002/`: receipt, before/after copies, and live checks.

Open `report.html` in each review directory after extraction. The live
checks cover G/H/S/Cp at 664 temperatures, ideal mixing, and both pure
endpoints, including with unpatched pycalphad 0.12.0. They do not validate
real alloy vapor.

### Superseded empirical Fe GAS comparator

The former `cp-002` / `gibbs-002` pair used a monatomic \(5R/2\) baseline,
a fitted polynomial, and a native two-state term. Its in-sample Cp RMSE
was 0.117 J/(mol Fe·K) on the same 31 Hultgren rows (298.15–3200 K);
it overshot the comparison-only JANAF Cp at 6000 K by 5.86 J/(mol Fe·K).
The Nave bundle retains the baseline XML and registry for comparison.
The full empirical reports and installation receipt remain in Git at
`ceb8ff4:librecalphad_databases/LC-steels_validation/FE/fe-gas-installed-fit.tar.xz`.

### Partition-sum model and replay

The ideal monatomic translational term gives \(5R/2\) at fixed pressure:
\(3R/2\) from the three translational degrees of freedom and \(R\) from
the ideal-gas \(PV\) contribution. An atom has no molecular rotation or
vibration. Instead, thermally populated electronic levels supply the
temperature-dependent part. Both inventories include the split ground
multiplet, with degeneracies \(g_i=2J_i+1\).
Set \(\theta_i=100hc\tilde\nu_i/k_{\rm B}\) in K for tabulated
\(\tilde\nu_i\) in cm\(^{-1}\), measured relative to the \(J=4\) ground
level. Retain its degeneracy of nine in the unnormalized sum
\(Z=\sum_i g_i e^{-\theta_i/T}\). Thus
\(C_p=5R/2+R(\langle\theta^2\rangle-\langle\theta\rangle^2)/T^2\),
with the Boltzmann average using \(g_i e^{-\theta_i/T}/Z\).
There are no adjustable Cp coefficients. Evaluate against the 31
Hultgren rows (298.15–3200 K) and compare with positive-temperature JANAF
rows through 6000 K. The finite neutral-level list is a truncation;
the ideal atomic model omits ions, molecular vapor and nonideality.

Use the companion reference-state builder to put
\(G=H_0-TS_0+(5R/2)T[1-\ln(T/T_{\rm ref})]-RT\ln Z\)
in `GGASFE` with \(T_{\rm ref}=298.15\) K and the pycalphad gas
constant. The mathematical baseline sets \(H_0=S_0=0\); only those
offsets are calibrated against the installed Fe liquid using the same
3133.345 K and 349.585 kJ/mol Fe JANAF targets as the installed
assessment. Keep the 1-bar source and fixed 101325 Pa evaluation
conventions explicit; no pressure conversion or pressure term is added.
The XML window remains the builder's \([0,10000)\) K; evaluate at
positive temperatures only and treat temperatures beyond 6000 K as
outside this review.

The detached full XML removes every GAS `GD` and introduces no
placeholder records. The new electronic contribution replaces both the
prior empirical polynomial and the native two-state term. The C GAS
endmember, condensed phases, SER, and installed database and registry
are preserved by the detached driver. This driver writes only to its new
output directory.

From the database repository root, use the extracted evidence directory.
Run [FE-fit-gas.py](FE-fit-gas.py) with the archived source records and
pre-installation database and registry to reproduce the comparison against
the empirical Fe GAS model. The archived Gibbs replay checks that pycalphad
matches the recorded build, `0.12.0+twostate.981af50`:

```sh
fe=librecalphad_databases/LC-steels_validation/FE
replay_dir=$(mktemp -d)
gas="$evidence/installed/gas/fe-gas"
inputs="$gas/cp-004/inputs"
python "$fe/FE-fit-gas.py" \
  --datasets "$inputs" \
  --database "$inputs/installed.xml" \
  --unary-seed "$inputs/unary-seed-source.xml" \
  --refstates "$inputs" \
  --level-inventory nave \
  --output-dir "$replay_dir/nave-replay"

python "$gas/gibbs-002/run.py" \
  --cp-bundle "$gas/cp-004" \
  --output-dir "$replay_dir/gibbs-replay"
```

Source JSON, registry/plugin and XML inputs are snapshotted with hashes.
Open the run's `report.html` for the Cp and reference-state checks;
`candidate/` retains the all-fixed Cp diagnostics. A generated XML or
registry copy is a review artifact.

The `nave` selection compares both inventories and exports the 846-level
candidate. The default `handbook` selects the 148 neutral levels in the
[NIST Fe I Handbook table](https://physics.nist.gov/PhysRefData/Handbook/Tables/irontable5.htm),
previously assessed in `cp-003`. The full Nave Table 1 contains 846 neutral levels,
including the 148 Handbook states, and is used as a separate edition. Preserve
the \(J=4\) ground zero and add the statistical weights of distinct levels at
exactly equal tabulated energies, giving 843 energy coordinates. The extra
levels extend the same electronic contribution; they require no new Cp term
or adjustable parameters. The Fe II limit is outside the neutral sum.

Compare both inventories with the same Handbook-based affine offsets before
re-anchoring only the selected inventory. Assess truncation on the same 31
Hultgren rows and the positive-temperature JANAF comparisons (report Cp
separately above 3200 K). These are evaluated references; JANAF's linked
enthalpy, entropy and Gibbs-function columns are not independent targets.
NIST ASD preserves largely the same levels on an updated calibration and
does not add a separate set of states. Use the full selected sum for detached
export while it is practical to evaluate directly.

## Read-only export audit driver

`audit_export.py` remains the FE-specific wrapper for the reusable audit runner.
It supports explicitly selected BCC_A2, FCC_A1, LIQUID, and GAS FE endmembers,
registering the existing LCRefState model builder and complete alias mask.
It does not fit models or modify assessment inputs.

The example plan and maintained, human-readable usage instructions now live in
[examples/endmember_export_audit](../../../examples/endmember_export_audit/README.md).
Follow that guide for setup, CLI/Python usage, report interpretation, and current
limitations. Confirm the live FE seed, phase scope, bounds, and normalization
bases before using it on assessment data; the example is not an approved plan.

The former BCC-only draft tied to shared `_fitted_params.json` has been retired.
Start from the shared null-input example and explicitly select the reviewed model
artifact, registry, seed, scope, and conventions. `candidate.json` is a result
snapshot, not a drop-in fitted-model input for the audit runner; a separately
reviewed mapping is required. Candidate fitting does not update an audit plan or
automatically audit an assessment export.

## Models and fitting conventions

### Export through the reference-state plugin

Use the companion `librecalphad-refstates` ESPEI plugin for unary Gibbs reference
states, coordinated with native parameters in the seed database. For Fe, map the
reviewed BCC model to `FE`, keep `FE-BCC_A2: "GHSERFE"`, and map other reviewed
phase models to `FE-PHASE` entries in `LCRefstates.json`. The fit file's outer
`FE -> phase -> model` nesting is not the plugin registry format.

Follow the [unary export guide](../../../docs/unary-reference-state-export.md)
before updating the registry or SER metadata. In particular, generate in a fresh
process and check for stale symbols/unary parameters in the seed database.
Current magnetic-parameter/formula and melt/two-state mismatches mean the existing
combined scripts must not be treated as a verified, complete export workflow.

To use numerical Debye fitting, supply a separate `--models` file for the BCC driver (or `--params` for the older helper) with the phase's lattice entry replaced by `"debye": {"theta": [250, [200, 400], "fit"]}`. Use `[300, "fix"]` to hold theta fixed, or omit the bounds to use `(1e-6, 2500)` K. Select only one of `einstein`, `holzapfel`, and `debye`; theta and any custom lower bound must be positive. Debye fits can be plotted and saved, but Gibbs reference-state generation and database parameter export are not implemented and explicitly reject these models. A Debye theta must not be substituted directly for pycalphad's Einstein theta.

Exact Debye Gibbs energy, enthalpy, and entropy are available numerically and as SymPy expressions through `libreCalphad.models.energy._debye_gibbs`, `_debye_enthalpy`, and `_debye_entropy`. These include zero-point energy `9R*theta/8` and use `S(0)=0`; enthalpy/entropy reference offsets must be added separately. Their integral expressions cannot be compiled by the current pycalphad/SymEngine backend, so these helpers do not enable database export. See the [energy expressions and usage](https://github.com/mfrichtl/librecalphad#debye-gibbs-energy-enthalpy-and-entropy).

The fitting objective is the norm of the relative Cp residuals. An observed Cp of exactly zero is an exact constraint: a matching prediction contributes zero, while a nonzero prediction receives an infinite objective. Nonfinite observed or predicted values also receive an infinite objective rather than being ignored. No epsilon or weighting floor is added, so the relative residuals for nonzero observations are unchanged. Experimental values rounded to zero should not be treated as exact zero-Cp constraints.

For a phase with a `melt` model, the selected lattice (Einstein, Holzapfel, or numerical Debye) and magnetic contributions remain active above `T_melt`; the other solid contributions are replaced by the melt correction. When `liquid_Cp` is specified, the fit fixes the melt expression's `a` parameter to `liquid_Cp - 3R` when a lattice contribution is present, so the total heat capacity approaches `liquid_Cp`.

The generated custom Gibbs reference state retains pycalphad's Einstein and Xiong solid contributions above `T_melt` and matches Gibbs energy and entropy at the boundary.

New Xiong fits follow `Cp = -T * d²G/dT²` using the
[corrected convention](../../../docs/unary-reference-state-export.md#magnetic-cp-and-ghs-convention).
The still earlier extra `T/Tcrit` factor in Cp is a separate historical issue;
it is not the low-temperature term placement that distinguishes the installed
fits from the current convention.
