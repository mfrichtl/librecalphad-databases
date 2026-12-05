# Fe–C joint assessment

## Current focus: condensed phases

- The detached `joint-007-delta` trial adds 11 δ liquidus and four δ solidus endpoints from [Buckley–Hume-Rothery (1960), Table I](https://archive.org/details/sim_iron-and-steel-institute-journal_1960-12_196_4/page/405/mode/1up) to the condensed MQM fit. It preserves unknown conjugate endpoints and the inherited source weights and holdouts. The deterministic refit slightly improves both branches and raises the peritectic by 0.44 K; the highest retained ESPEI draw worsens both branches and lowers it by 3.50 K. Retain the parent MQM for comparison while pursuing independent δ evidence. The local report records the phase diagrams, residuals and replay.
- The detached `joint-008-bcc-curvature` review replays the retained ESPEI likelihoods from `joint-007-delta`, then refits the same nine coefficients and 603 rows at each fixed BCC curvature. The endmember correction cancels the added insertion slope at infinite dilution for fixed coefficients. The report checks the three condensed scopes and the Fe-rich δ and α regions, with the same 40 whole-source holdouts and 12 same-source γ checks. See `report.html` for the comparison, equations, inputs and replay. From the database repository root, in the recorded scientific environment:

  ```sh
  fe=librecalphad_databases/LC-steels_validation/C-FE
  PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  PYTHONPATH="$PWD" python "$fe/review_bcc_curvature.py" \
    --parent "$fe/joint-007-delta" --output /path/to/new-run
  ```

- Zero curvature reproduces the δ-targeted TRF reference. The positive arm improves \(Q\) by 0.295 but lowers the peritectic by 0.195 K and predicts a carbon-rich `BCC_A2` field. The three eutectic separations are 17.95–18.00 K, against the withheld 3.50 K from Chicco–Thorpe heating arrests. Retain zero curvature as the reference for future comparisons.

- [ ] Resolve the [Adcock (1937) archive](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Adcock1937-delta-ferrite.md)'s Fig. A temperature conversion and specimen crosswalk. The raw Table II EMFs and approximate Table III limits are archived disabled. The [1962 JISI exchange](https://archive.org/details/sim_iron-and-steel-institute-journal_1962-02_200_2/page/142/mode/1up) remains access-restricted. Review independent δ–liquid and δ–austenite boundaries, the peritectic, and the α-ferrite holdouts together because both ferrite regions share `BCC_A2`.

## Deferred: vapor

- [ ] Revisit the atomic gas trial (`joint-006-gas`) after the condensed assessment. The unrestricted calculation selected a high-carbon `BCC_A2` phase plus gas at the isolated liquid–gas–graphite tangents at 1, 10, and 100 kPa. Recheck this extrapolation against the improved condensed models before using the calculated alloy vapor boundaries.
- [ ] Obtain independent absolute Fe partial pressures over Fe–C melts (Yavoiskii et al., 1971; [Svyazhin et al., 2016](https://doi.org/10.1007/s11015-016-0250-6)). Ueda's normalized effusion ratios are already counted once and do not anchor absolute pressures. The primary pressure evidence and overlap checks are tracked in the [C–Fe source checklist](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/future-sources/C-Fe.md#high-temperature-and-invariant-checks).
- [ ] Review species-resolved carbon-vapor evidence before extending the atomic model to carbon-rich vapor or interpreting graphite sublimation.
