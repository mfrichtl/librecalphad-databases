# LibreCalphad databases

This repository owns the CALPHAD database files, generation seeds/configuration,
validation examples, assessment workflows, and installed-fit evidence. The
[LibreCalphad tools](https://github.com/mfrichtl/librecalphad) package owns
reusable fitting, scientific helpers, and property models. The dependency
is one-way: assessment workflows use the tools; fitting does not use this package.

## Load a database

From this checkout, `python -m pip install .` installs the Python loader and
its database resources. The raw files in `librecalphad_databases/`
can also be passed directly to pycalphad, without installing the fitting tools.

```python
from librecalphad_databases.db_utils import load_database

db = load_database("LC-steels-thermo.xml")
```

LC-steels GAS uses neutral monatomic Fe and C reference expressions with no
native `GD` records. Mixed C–Fe GAS and its pure endpoints no longer depend
on pycalphad's missing-`GD` fix for this phase. The
[carbon GAS assessment](librecalphad_databases/LC-steels_validation/C/README.md#installed-monatomic-carbon-gas)
documents the engine patch used to replay the previous database.

This replaces `libreCalphad.databases.db_utils.load_database`. Other former
`libreCalphad.databases.*` modules likewise moved to `librecalphad_databases.*`,
as did the database-specific unary trial/baseline/implementation modules under
`libreCalphad.fitting`. The legacy registry writer is now in
`librecalphad_databases.refstate_registry`. There are no old import shims.

- [LC-steels Fe assessments](librecalphad_databases/LC-steels_validation/FE/README.md)
  and [carbon assessments](librecalphad_databases/LC-steels_validation/C/README.md)
  document the installed models and the original review archives.
- [Unary Al source audit and fit setup](librecalphad_databases/LC-steels_validation/AL/README.md)
  inventories the evidence and prioritizes primary calorimetry.
- [mf-steel and support databases](librecalphad_databases/README.md) describe the
  legacy files and validation examples. They have not been reassessed in the split.

## Assessment development

Install both projects into the same environment. For local source checkouts:

```sh
python -m pip install /path/to/librecalphad '.[test]'
MPLBACKEND=Agg python -m pytest -q tests
```

Use `.[assessment]` instead of `.[test]` to run workflows without pytest.
The wheel ships the database files and reusable workflow modules; the checkout
also contains the Fe/C scripts, validation examples, and evidence archives.
Live generation uses separately supplied
[ESPEI-datasets](https://github.com/mfrichtl/ESPEI-datasets) inputs and the
[LCRefState plugin](https://github.com/mfrichtl/librecalphad-refstates).
The test suite uses isolated fixtures and does not require those checkouts.

- [Database testing and validation](docs/database-testing.md)
- [Unary export and LCRefState](docs/unary-reference-state-export.md)
- [Molar-volume parameters and pycalphad reproduction](docs/molar-volume.md)
- [Thermochemical trials](docs/thermochemical-trials.md) and
  [nonstable baselines](docs/nonstable-unary-baselines.md)
- [Joint phase fitting with ESPEI](docs/joint-phase-fitting.md)
- [Read-only audit walkthrough](examples/endmember_export_audit/README.md)
- [Scoped implementation](docs/endmember-implementation.md) and
  [integration](docs/endmember-integration.md)

The database file history was extracted from the combined LibreCalphad repository
at `09e08f7`. Original commit IDs are retained there. Archived reports, manifests,
and replay scripts were copied unchanged; for pre-split replays, use the recorded
tools/refstates revisions and original paths in a disposable workspace. The
[historical notebooks](examples/historical/README.md) are not current examples.
