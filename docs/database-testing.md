# Database testing and validation

**Add validation rows when the database grows. Add a pytest case when there is
a distinct database-owned behavior or failure mode to cover.** A new chemical
system should usually need data and review evidence, with no new test module.

## What to run

| Change | Checks |
| --- | --- |
| Workflow code | Run the focused tests, then the full `tests/` suite. Use small synthetic fixtures and disposable outputs. |
| Database records | Scan the installed XML for integrity and run catalog checks against the prior XML to select affected states and comparisons. Review the assessment evidence for affected states the catalog does not cover. |
| Release, engine change, catalog change, or uncertain impact | Run the entire catalog without `--against`. |

With both packages installed (see the [README](../README.md)), run from the
checkout root:

```sh
MPLBACKEND=Agg python -m pytest -q tests

# Database integrity and affected assessment comparisons.
# Supply an actual prior installed XML, e.g. saved with git show before editing.
python -m librecalphad_databases.validation \
  librecalphad_databases/LC-steels-thermo.xml \
  --catalog validation/lc-steels.json --against /path/to/prior-LC-steels-thermo.xml

# Integrity plus the entire catalog, without an affected-state filter.
python -m librecalphad_databases.validation \
  librecalphad_databases/LC-steels-thermo.xml --catalog validation/lc-steels.json
```

Omit `--catalog` to do only the structural scan. That scan always checks the
entire current database for unknown phases, invalid ordered constituent arrays,
duplicate parameter identities, undefined symbols, and cyclic definitions.
An ordinary parameter identity includes phase, ordered sublattices, parameter
type, order, and diffusing species. References and expression values do not
make duplicate identities valid. For `MQMX`, preserve the order of the
constituents within each sublattice and also compare the mixing code,
exponents, and any additional mixing constituent and exponent.
The catalog can also declare phases that must
exist regardless of the affected-state filter.

Scoped validation compares parameter expressions and follows modified symbols
through aliases in both versions. A comparison runs when any term's state is
affected, including an unchanged endmember compared to a changed reference.
Any affected MQMQA parameter selects the whole phase: its catalog states
describe internal quadruplets, while the records name cations and anions.
Phase definitions, reference states, or affected order/disorder links trigger
a full run. The count is **evaluated catalog rows**; zero rows or a passing
catalog does not establish coverage of every affected composition, phase or
condition. If a new endmember or shared-reference consumer has no matching
rows, add suitable comparisons or record the gap with the assessment review.

## How to add coverage

- Add representative anchors to [the LC-steels catalog](../validation/lc-steels.json).
  Declare phase, components and site fractions in sublattice order. Include
  zero fractions explicitly for other constituents active in the selected
  component set. A row supplies temperature (K), pressure (Pa), one property
   (`GM`, `HM`, `SM`, `CPM` or `VM`), and the state coefficients. A difference uses
  `+1` for the target and `−1` for its comparator. The quantities are pycalphad
   molar outputs: J/mol atoms for G and H, J/(mol atoms·K) for S and Cp,
   and m³/mol atoms for V; site
   ratios come from the database. For MQMQA, specify the model's internal
   quadruplet fractions in `sublattices`. `DGM_DP` evaluates
   \((\partial G_M/\partial P)_{T,Y}\) in m³/mol atoms at those fractions;
   this is explicit and does not substitute for native `VM` or equilibrate
   the internal sites. Use `expected` and an absolute `atol` in the
   same units, or `above`/`below` for a strict bound. A phase crossing normally
   needs checks on both sides.
- To export a detached database with open upper temperature intervals, use
  `librecalphad_databases.db_utils.write_database_xml(database, path)`.
  The installed pycalphad-xml writer cannot convert the symbolic infinity
  endpoint. The helper retains the open bounds in XML. Reload the export and
  verify stored records, including the expression-free `MQMZ` coordinations,
  and check the relevant thermodynamic properties separately.
- Cite the exact validated `ESPEI-datasets` record for evaluated or experimental
  anchors. Identify derived checks as model predictions and cite the assessment
  or reference convention. Select tolerances and probes from independently
  reviewed evidence, rather than accepting values from an unreviewed candidate.
  Keep full temperature grids, experimental residuals and fitting runs in the
  assessment evidence.
- For workflow changes, test at the layer that owns the contract. Run one
  representative fit through a public entry point, then test phase-specific
  wiring with small smoke cases. Use a unary fixture and an ordered compound
  with non-unit site ratios where the distinction affects behavior. Avoid
  multiplying every error case across both fixtures or asserting exact report
  wording. Parametrization should distinguish behavior, not repeat it.
- Retain independent native/export and XML parity cases where the installed
  engine can differ from the fitting model. Retain distinct safeguards for
  out-of-scope writes, hash/authorization failures, stale shared-symbol review,
  and incomplete output. Generic scientific formula and optimizer tests belong
  in `libreCalphad`; end-to-end assessment replays belong in assessment evidence.
