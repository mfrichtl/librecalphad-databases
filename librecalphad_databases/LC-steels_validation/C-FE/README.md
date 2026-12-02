# Fe–C joint assessment

## Current focus: condensed phases

- The detached `joint-007-delta` trial adds 11 δ liquidus and four δ solidus endpoints from [Buckley–Hume-Rothery (1960), Table I](https://archive.org/details/sim_iron-and-steel-institute-journal_1960-12_196_4/page/405/mode/1up) to the condensed MQM fit. It preserves unknown conjugate endpoints and the inherited source weights and holdouts. The deterministic refit slightly improves both branches and raises the peritectic by 0.44 K; the highest retained ESPEI draw worsens both branches and lowers it by 3.50 K. Retain the parent MQM for comparison while pursuing independent δ evidence. The local report records the phase diagrams, residuals and replay.
- [ ] Seek independent Fe-rich δ measurements in [Adcock (1937), *An Investigation of the Iron-Carbon Constitutional Diagram. Part 1 — Preliminary Survey of the δ Region*](https://its90.nist.gov/Ref4System/Elements/Fe), *J. Iron Steel Inst.* **135**, 281–292, and check the [Buckley–Hume-Rothery (1962) discussion](https://archive.org/details/sim_iron-and-steel-institute-journal_1962-02_200_2/page/142/mode/1up) for calibration. Review both δ–liquid and δ–austenite branches, the peritectic, and the low-temperature α-ferrite holdouts because both ferrite regions share `BCC_A2`.

## Deferred: vapor

- [ ] Revisit the atomic gas trial (`joint-006-gas`) after the condensed assessment. The unrestricted calculation selected a high-carbon `BCC_A2` phase plus gas at the isolated liquid–gas–graphite tangents at 1, 10, and 100 kPa. Recheck this extrapolation against the improved condensed models before using the calculated alloy vapor boundaries.
- [ ] Obtain independent absolute Fe partial pressures over Fe–C melts (Yavoiskii et al., 1971; [Svyazhin et al., 2016](https://doi.org/10.1007/s11015-016-0250-6)). Ueda's normalized effusion ratios are already counted once and do not anchor absolute pressures. The primary pressure evidence and overlap checks are tracked in the [C–Fe source checklist](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/future-sources/C-Fe.md#high-temperature-and-invariant-checks).
- [ ] Review species-resolved carbon-vapor evidence before extending the atomic model to carbon-rich vapor or interpreting graphite sublimation.
