# Fe BCC and FCC candidate drivers

`FE-fit-bcc.py` and `FE-fit-fcc.py` are thin entry points for the shared Fe Cp
workflow. It uses the fit-only adapter and review-bundle saver. With the package
installed, run from the repository root:

```sh
python3 librecalphad_databases/LC-steels_validation/FE/FE-fit-bcc.py \
  --datasets /path/to/ESPEI-datasets/datasets \
  --models /path/to/FE-params.json \
  --output-dir librecalphad_databases/LC-steels_validation/FE/fe-bcc-001
```

All paths are explicit and relative paths use the working directory, not the
script directory. The output must be new and its parent must exist. Importing
the driver or requesting `--help` performs no fitting, source-data reads, scientific
imports, plugin discovery, or assessment writes. `main()` owns CLI execution.

Each driver reads only its phase section (`BCC_A2` or `FCC_A1`) of the selected
settings file, preserves its values/instructions, and requires configured Xiong
`p` to be fixed at `0.37` for BCC or `0.25` for FCC. It rejects a conflicting
setting rather than overriding it. No magnetic,
melt, or other model is inserted when absent. Numerical models/optimizer defaults
remain the reusable fitter's responsibility; no offsets are calibrated here.

### Narrow dataset-reader contract

- Recursively read `*.json` files in sorted path order and select exact
  `phases: ["BCC_A2"]` or `["FCC_A1"]` (as appropriate),
  `components: ["FE", "VA"]`, `output: "CPM"` matches.
  This preserves the former exact-list selection, including component order.
  Non-dataset JSON and nonmatching records are ignored, not fitted.
- `disabled` must be boolean on matching records; true records are skipped before
  validating their numerical payload. No tags file is applied automatically.
- Selected records must declare a manual solver with exactly one `FE:VA`
  configuration, two positive finite site ratios, a nonempty reference, one
  positive finite pressure, and finite nonnegative temperatures. CPM values have
  shape `(1, number_of_temperatures, 1)`. A scalar temperature is converted to a
  one-item sequence; numeric strings/numbers are converted to floats, like ESPEI
  numeric cleaning. Nonfinite Cp observations are retained so the fitter can
  classify/save an invalid candidate, not silently excluded.
- Malformed JSON anywhere in the selected tree is an input error; malformed
  selected records are errors, not silently dropped. This is a narrow unary CPM
  reader, **not full ESPEI schema validation or a replacement dataset loader**.
  It imports neither ESPEI nor the reference plugin and performs no unit,
  site-ratio, molar-basis, reference-state, or pressure correction. Other supplied
  fields are retained as metadata; Cp models depend on temperature only.

The default `--normalization-basis` explicitly declares supplied experimental Cp
without unit/site-ratio conversion or independent normalization verification.
Override that declaration if a more specific basis has been established. A basis
string is not validation or a conversion request.

Caller provenance records the explicit phase/ordered target, selection,
dataset count, relative dataset filenames, selected-file SHA-256 hashes, and the
settings filename/hash. Absolute input-root paths are not discovered or saved.
The adapter additionally captures the selected numeric data and model configuration.

### Exit status

- **0:** converged candidate or valid all-fixed evaluation, with a completed review
  bundle. Neither outcome is scientific approval.
- **1:** non-converged or invalid candidate, saved with diagnostics/plots first.
- **2:** argument, selected-input, known backend, or output-writing error. No bundle
  is claimed complete on failure; a failed save may retain partial marked evidence.

There is no `--export` switch or fall-through into promotion. Shared
`_fitted_params.json`, `_fit_diagnostics.json`, `FE-params.json`, existing plots,
registries, SER metadata, and databases remain unchanged. The export-audit runner
expects an explicitly selected model dictionary, not `candidate.json`; no automatic
registry mapping or audit-plan rewrite is performed by a candidate run.

The combined BCC and FCC assessment scripts have been retired. Use the fit-only
drivers for candidate generation and invoke thermochemical review separately.
See the [FE assessment README](../librecalphad_databases/LC-steels_validation/FE/README.md)
for assessment-specific usage and audit-input guidance.
