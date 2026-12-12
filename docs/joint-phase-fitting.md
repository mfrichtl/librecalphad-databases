# Joint phase fitting with ESPEI

Use this workflow for a detached CALPHAD assessment in which activity,
phase-boundary, and thermochemical data constrain several phases at once.
It covers the deterministic and ESPEI MCMC paths used for the Fe–C
BCC/FCC/cementite/liquid candidates.

## Prepare the seed and evidence

1. **State the phase sets and reference conventions.** Choose a seed
   explicitly and verify its endmembers, site ratios, energy basis, and
   effective unary properties on the actual pycalphad engine. Freeze the
   reviewed references and Cp shapes used by the trial. For Fe–C, add C to
   the interstitial sublattices of the detached BCC and FCC phases and use
   the same graphite reference for dissolved C and cementite formation.
   Check the interpolation of native magnetic, lattice and two-state terms
   after adding endmembers. Preserve the pure endpoints.
2. **Name the fitted terms.** Start with an effective dilute insertion
   energy, low-order interactions, or the minimum compound offset that
   the observations constrain. Document what each term represents and
   where it extrapolates. For a fixed compound Cp shape, an affine Gibbs
   correction changes H and S without changing Cp. Compare enthalpy-only
   with a free slope at a declared temperature pivot on the same data and
   weights before deciding whether the slope is identifiable. If the
   thermochemical or model choice is unresolved, ask before fitting.
3. **Build an explicit allowlist.** Use validated
   [ESPEI-datasets](https://github.com/mfrichtl/ESPEI-datasets) JSON records
   for every observation, reference input, and comparison. Record exact
   files, source and dataset revisions, hashes, row selections, units and
   phase mappings. Check overlap across papers, calibrations, and
   derived quantities. Keep fitting, whole-source holdout, and evaluated
   comparison sets separate. An enabled record is eligible for selection;
   it is not selected by default. Document any deliberate use of a
   disabled record through a supported adapter.

## Choose and verify the likelihood

| Evidence | Fit treatment | Preflight check |
| --- | --- | --- |
| Single-phase activity | Use ESPEI's `ACR_*` chemical-potential target, \(\mu_i^\mathrm{ref}+RT\ln a_i\), with the sample restricted to the measured phase. | Verify the exact \(T,P\), activity standard, positive activity, and finite reference. With the ESPEI 0.9.1 graphite-reference failure seen in Fe–C, explicitly map `GRAPHITE` to `GRAPHITE_A9` and evaluate the reference in a unary C workspace. Use a separate unary liquid-Fe calculation for the pure-liquid-Fe standard. Use `float(pycalphad.variables.R)`. |
| Solution/solution phase boundary | Start with native ESPEI `ZPF` driving forces in the intended phase set. Inspect the predicted **composition** at each reported endpoint as well as the driving force. | Verify the hyperplane and effective weight. A small driving force can coexist with a sizeable composition bias. If fitting compositions directly, solve the pair-restricted common tangent at the measured \(T,P\) and use \(x_{\rm pred}-x_{\rm obs}\) only for reported endpoints. Never fill in a `null` endpoint as an observation. |
| Solution/stoichiometric solvus | When the native score is flat or invalid, use the solution tangent at the observed composition: \(r=\sum_j x_{j,\mathrm{compound}}\mu_{j,\mathrm{solution}}-G_{\mathrm{compound}}\). | Check the compound's energy normalization and that the tangent is evaluated at the reported **solution** composition. In Fe–C, graphite has \(x_C=1\) and cementite has \(x_C=1/4\); these are model stoichiometries, not observed endpoints. |
| Unsupported reaction observable | Reduce it in a scoped residual with explicitly declared reaction, gas standards, stoichiometry, and reference inputs. | Verify primary rows and their shared specimen or calibration groups. For Browning, divide the methane/iron–cementite reaction energy by four to compare per mole of atoms; an evaluated formation curve from the same runs is not additional evidence. |

A residual adapter **replaces** the original contribution for those
observations. Record the native failure or lack of sensitivity, the exact
replacement equation, and independent parity against pycalphad on the
initial and returned candidates. For composition solvers, check that the
intended tie exists and verify the returned endpoints. Diagnose solver
failure separately from an inadmissible phase state. Do not silently drop
rows, convert invalid driving forces to favorable zeros, or let a failed
proposal reduce the number of scored observations.

Report each residual in physical units and in the weighted objective.
For example, group balancing can use
`sigma_eff = base_scale * sqrt(scored_count_in_group) / dataset_weight`.
Choose and justify the scales, counting only scored terms. Preserve
declared sample/source grouping and explicit dataset weights. Label
balancing scales separately from measured uncertainty; they do not by
themselves imply a calibrated statistical likelihood.

## Fit, then sample when useful

- **Deterministic reference.** Preflight all residual blocks and solve from
  a physically plausible seed in named, scaled coordinates. Save initial
  and final values, parameter sensitivity or Jacobian conditioning, stopping
  reason, evaluation counts, and per-source residuals. Record which rows
  each stage actually used. Evaluate compound-offset alternatives against
  the same objective and holdouts.
- **Matched comparison.** If testing a new likelihood, evaluate the prior
  candidate on it and run a new deterministic reference on it. Compare the
  MCMC result with that reference as well as with the prior candidate.
  Changing the objective and optimizer together does not isolate the
  optimizer's effect. Compare target improvements with activity, solvus
  and held-out errors; a smaller total does not erase a worse source term.
- **Matched source additions.** To test new data under the same likelihood,
  start each refit from the same verified deterministic coefficients.
  Keep existing row groups, weights, and holdouts unchanged. Declare groups
  for the added data and verify that shared rows retain their effective
  scales. Score every candidate on each identical row selection before
  comparing objectives; raw totals from different selections are not
  comparable. Report physical-unit errors on added sources even for arms
  that held them out. Treat withheld observables from the same paper
  separately from independent whole-source validation.
- **Matched parameter release.** Fit the fixed and free cases on identical
  rows, weights, starts for all shared parameters, and solver settings.
  For an affine compound correction use the same temperature pivot in
  both arms and verify the unchanged heat capacity and the analytical
  shifts in G, H and S after XML reload. Report changes in withheld
  invariants and individual data blocks alongside the objective change.
  Projecting a new parameter's residual sensitivity off the other fitted
  columns is a local diagnostic; source-balancing scales do not give it
  an experimental confidence-interval interpretation.
- **ESPEI MCMC.** Use `EmceeOptimizer` with the verified native and adapted
  *log likelihoods*. Record the prior or zero log prior, sampler and engine
  versions, parameter scales/order, initial walker distribution, seeds,
  independent ensembles, warmup rule, and phase-domain rejection rule.
  Save walker traces and log probabilities, including checkpoints. Verify
  dimensions and likelihood values before reusing a trace. Report acceptance,
  between-ensemble behavior and autocorrelation relative to retained length.
  State how the exported draw was chosen. A highest-probability retained draw
  is neither a proven optimum nor evidence of posterior convergence, and
  short-run draw ranges are descriptive.

### Compare alternative liquid models

For a pair-approximation modified quasichemical liquid, compare against a
refitted conventional liquid with the same effective pure endmember
Gibbs functions and a comparable parameter budget. Keep a separate
comparison to the existing liquid when it includes fixed alloy-state
contributions that are not part of the matched unary interpolation.
Keep source weights and withheld invariants identical across the refits.
Record the chosen coordination numbers and exchange-energy convention.

Evaluate the liquid at equilibrated internal pair populations at each
bulk composition. Compare the resulting Gibbs energy, chemical
potentials and common-tangent endpoints against equilibria from the
reloaded native XML. A one-species spectator sublattice in the `SUBG`
model can represent binary pairs; verify the reduction and unary limits
before using it with other system definitions. Verify phase topology and
report both computational cost and the effect on competing data blocks.
Binary fit quality does not validate multicomponent interpolation.

### Extend an MQM assessment to vapor

For a first Fe–C vapor trial, carry over the reviewed monatomic Fe and C
gas references and declare their standard pressure. Encode the ideal-gas
`RT ln(P/P°)` term once per atom in the detached XML. Check unary reference
and pressure parity as well as both chemical potentials in the gas solution.
This model covers neutral atoms only; carbon cluster vapor requires a
separate species assessment.

For Ueda's effusion series, use the Fe partial-pressure ratio relative to
pure liquid Fe at the same temperature. The gas standard state cancels
inside the logarithmic ratio. Reuse the existing activity observations
and weights exactly once; the chamber pressure is a method condition.
Test residual parity at shared coefficients before interpreting an ESPEI
refit. Pure-element calibration anchors are reference checks; independent
alloy partial pressures are needed to validate absolute predictions.

Report phase-restricted vaporization tangents separately from the native
unrestricted phase field at each pressure. Keep the original condensed
comparison window visible and label the high-temperature extrapolation,
including any reentrant solid phase. Agreement between the tangent and the
exported model verifies the calculation, not the high-temperature phase
assemblage.

See the [Fe–C assessment checklist](../librecalphad_databases/LC-steels_validation/C-FE/README.md)
for the condensed-phase priority and deferred vapor work.

## Validate the export and report the next experiment

Reload the detached database and check fitted properties and reference
parity at observation temperatures and relevant branch boundaries. Map
phase diagrams from the **reloaded export**. State axes, units, range,
pressure and active phases. For Fe–C, compare the graphite branch, the
explicitly graphite-suppressed cementite branch, and an unrestricted
condensed calculation with both carbon phases. A suppressed-phase diagram
does not establish unrestricted topology. Check invariant temperatures,
endpoints, and common tangents; distinguish numerical checks from comparisons
against experimental or evaluated evidence.

Pair the full-range diagram with labeled detail panes wherever a small,
data-rich region is compressed enough to hide the phase boundaries or
overlap the experimental points. Choose temperature and composition limits
that show the measured series and the adjoining boundaries, and mark the
zoom window on the overview. In Fe–C, show the dilute, low-temperature,
Fe-rich `BCC_A2` field and its measured solvus endpoints. Label the axes,
units, pressure, and phase scope in each pane. Use the same reloaded export,
phase selection, and source markers as in the corresponding overview; if
the overview calculation is too coarse for the zoom, recalculate on a
finer local grid. Show calculated boundaries as lines and measured
endpoints as unconnected points, and embed the detail panes in the
standalone report.

Publish a standalone HTML report with embedded figures, the exact fitted
and baseline equations, weights, data and residual tables, and the diagrams.
Use lines for predictions and unconnected points for observations. Break
curves at discontinuities and coverage gaps. Include an **assessment of how
to improve the fit**: identify the largest consequential discrepancy, say
whether the evidence points to the objective, model, optimizer or data gap,
and propose one controlled next change. Say what stays fixed in that
comparison, what holdouts and stability checks would judge it, and which
primary evidence is still missing. Keep the recommendation distinct from
what was actually run.

If improving one observable degrades another, vary one residual scale at
a time in matched deterministic fits. Keep the selected rows, reference
conventions, parameterization, and holdouts fixed. Compare physical-unit
errors by phase, source, and temperature range, and tabulate the effect on
the exported diagrams. A scale sweep is sensitivity analysis: use it to
identify conflicts and needed measurements, rather than tuning weights to
the holdouts. Add a term only when its physical role and independent
constraints are clear.

## Replay and amend reports

The [Fe–C archive](../librecalphad_databases/LC-steels_validation/C-FE/README.md#retained-evidence-and-replay)
contains the selected installation evidence and pinned replay inputs, separate
from the live database. The following historical commands apply to the named
original run snapshots where available. Use a fresh directory and copy only
the replay inputs listed in the run's `README.md`. Activate the recorded
environment, including the pinned pycalphad revision and, for
`joint-002-mcmc`, the matching emcee version.

For `joint-001` (deterministic), from the fresh directory:

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
touch .incomplete
python fit.py run
python diagrams.py
python report.py
python verify.py --finalize
```

For `joint-002-mcmc`, include its archived `parent/` subset and `inputs/`.
From that separate fresh directory:

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python sample.py 8
python review.py
```

`8` is the worker count. For read-only verification of a **completed**
bundle, run `python verify.py` for `joint-001` or `python review.py` for
`joint-002-mcmc` in the original run directory with the recorded environment
and `PYTHONDONTWRITEBYTECODE=1`. Keep incomplete evidence separate from
completed candidates.

For `joint-003-liquidus`, copy its matched-fit drivers and archived inputs
into a new directory as listed in its `README.md`. Use the pinned
`joint-002-mcmc` deterministic parameters and engine environment:

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
touch .incomplete
python refit.py fit
python assess.py evaluate
python assess.py report
python assess.py verify
```

Compare the baseline, Chicco–Thorpe-only fit, and combined fit down each
column of the objective matrix. The Ruer–Goerens liquidus is held out
only in the first two models. The primary heating arrests and inferred
eutectic composition comparisons are excluded from all objectives.
`python assess.py verify` can also check an existing complete bundle
without rerunning the fits or rewriting the report.

For an amendment, create a **report-only edition** in a new sibling directory.
Verify the original manifest and report/figure hashes, preserve embedded
figures and evidence, and resolve links back to the original bundle. Record
and hash the new report, explicitly link its source manifest, and leave
both the original and downstream fit bundles intact. Report review is not
a refit, a new fit candidate, or authorization to install a database.
