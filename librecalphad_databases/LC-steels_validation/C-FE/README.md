# Fe–C joint assessment

## Installed joint-013 and Fe–C molar volumes

[`LC-steels-thermo.xml`](../../LC-steels-thermo.xml) uses the full-Lobo-weight
joint-013 occupied-site energies. `BCC_A2` and `FCC_A1` have `FE,VA` on the
metal sublattice and `C,VA` on the interstitial sublattice. The unary vacancy
terms are retained; the carbon-bearing vacancy endmembers use the same
substitutional vacancy energy plus the selected interstitial insertion
energy. `CEMENTITE_D011` remains stoichiometric Fe₃C.

The `SUBG` liquid preserves the pure-liquid Gibbs references and atmospheric
exchange. Include `VA` for its spectator anion when constructing a
pycalphad `Model`. Obtain liquid volume from `∂GM/∂P` at the relaxed pair
fractions; SUBG has no native `VM`.

| Volume assessment | Data used | Baseline → fitted RMSE (cm³/mol atoms) |
|---|---|---:|
| FCC single C insertion term | 44 Ridley–Stuart lattice-derived volumes | 0.4893 → 0.0121 |
| Liquid single Fe–C pair-exchange term | 106 Ogino and 6 Jimbo–Cramb density-derived volumes | 0.2238 → 0.0486 |
| Fe₃C thermal expansion | 31 Wood Fig. 3(a) points, 4.2–600 K | 0.02248 → 0.00085 |

The 47 independent Onink FCC states give an RMSE of 0.0268 cm³/mol atoms.
Whole-source liquid holdouts give 0.0540 (Jimbo–Cramb) and 0.0580 (Ogino).
The most dilute Ogino alloy does not improve. The Fe volume pairs remain
frozen. There is no fitted BCC carbon, graphite, or pure liquid-C volume
and no compression model. See the [density policy](../../../docs/molar-volume.md#comparing-with-the-original-observations).

At 101325 Pa the vacancy-enabled model gives **1771.16490 K** and
**0.32139/0.69939/2.10693 at.% C** (δ/γ/liquid), about +1.01 K relative to
the vacancy-free joint-013 seed. The relaxed Fe-site vacancy fractions are
\(3.62\times10^{-5}\) in δ and \(1.84\times10^{-4}\) in γ. Gustafson gives
1767.76007 K and 0.43072/0.79347/2.40661 at.% C. The volume additions leave
the peritectic and the three atmospheric diagrams unchanged within
numerical precision.

## Retained evidence and replay

[`fe-c-joint-013-installed-fit.tar.xz`](fe-c-joint-013-installed-fit.tar.xz)
is the Git-tracked installation evidence archive. Extract it outside the
checkout and verify the per-file hashes:

```sh
fe=librecalphad_databases/LC-steels_validation/C-FE
evidence=$(mktemp -d)
tar -xJf "$fe/fe-c-joint-013-installed-fit.tar.xz" -C "$evidence"
(cd "$evidence" && shasum -a 256 -c SHA256SUMS)
```

| Evidence | Path in the archive |
|---|---|
| Installed XML, volume equations, source snapshots, parity and diagrams | `joint-013-live-installation/report.md` |
| Selected full-Lobo-weight fit and model-selection results | `joint-013-lobo-weights-verified/report.html` |
| Fixed-coefficient comparison with Gustafson and the pinned control | `joint-013-gustafson-benchmark/report.html` |
| Complete pinned ferrite/solvus control and replay inputs | `joint-011-pressure/` |
| Inherited cementite Cp/Gibbs pair and transfer evidence | `cementite/cp-005/`, `cementite/gibbs-003/`, `cementite/working-001/`, `cementite/implementation-001/` |

`archive-index.json` distinguishes complete bundles from the selected-fit
and benchmark snapshots. Their original manifests record provenance; use
`SHA256SUMS` to verify the retained subsets. The archive omits unselected
joint-013 XML exports, redundant standalone runs, and incomplete runs. The older
assessment summaries and commands are in this README at commit `0fbd3c3`.

Replay the installation review into a fresh directory, using the recorded
scientific environment and the independent `ESPEI-datasets` repository:

```sh
control="$evidence/joint-011-pressure"
installed="$evidence/joint-013-live-installation"
selected="$evidence/joint-013-lobo-weights-verified"
diagram_styles=$(dirname "$(find "$control" -name diagrams.py | head -1)")
export PYTHONPATH="$PWD" PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$fe/stage_joint013.py" --prior "$installed/prior-LC-steels-thermo.xml" \
  --selected "$selected" --datasets ../ESPEI-datasets --output "$evidence/replay"
python "$fe/review_joint013_installation.py" --run "$evidence/replay" \
  --gustafson "$installed/cfe_gus.tdb" --diagram-styles "$diagram_styles"
```

## Working seed and ferrite control

For detached Fe-rich high-temperature work, use the archived
`joint-013-lobo-weights-verified/Fe-C-offset-slope-full.xml`. Preserve the
full Lobo–Geiger weight: dropping it improves the vacancy-free peritectic
by only 0.10 K and changes each endpoint by less than 0.008 at.% C. Two
deterministic replays reproduced \(Q=332.80931175\); the best retained ESPEI
draw gave \(Q=332.80958637\) and moved the peritectic by only +0.0012 K.

Use `joint-011-pressure/Fe-C.xml` as the lower-temperature ferrite and
solvus control. The selected joint-013 fit improves the δ solidus and
liquidus, but raises relative RMSE on Hasebe's graphite solvi from 4.2%
to 10.5% and on the ferrite-side α/γ ties from 1.9% to 16.1%. Its
Smith 619 °C activity comparison improves while the conditional
Darken–Ryba 700 °C mass-gain comparison worsens. Joint-014 offsets and
the MCMC draws were comparisons.

## Required Gustafson benchmark

Include P. Gustafson, *A thermodynamic evaluation of the Fe–C system*,
Scand. J. Metall. **14** (1985), 259–267, in every future C–Fe fit review.
Use `joint-013-live-installation/cfe_gus.tdb` from the archive as an explicit
input, separate from the fit seed. It is the unmodified NIMS transcription
dated 2014-05-20 (Hashimoto, Abe and Sawada), SHA-256
`a218b44222fa6539f4443429007a931cc8cc9aa64c7a78a76916dcd3a3e54bad`.
Record the filename, verified hash and engine versions. Keep its predictions
outside the objective.

- Compare reloaded exports against the same observations, weights and
  holdouts. Use each database's own unary graphite reference for carbon
  activity. Compare all peritectic coordinates, δ boundaries, ferrite
  activity, graphite/cementite solvi, α/γ ties and liquid endpoints.
- Match phase scopes. Gustafson's `GRAPHITE` and `CEMENTITE` map to
  `GRAPHITE_A9` and `CEMENTITE_D011`. Include Fe-rich detail panes and
  identify unmatched scopes.
- Use 101325 Pa for atmospheric diagrams and endpoints. Preserve measured
  pressures for other observations. Gustafson has no molar-volume or
  compression model; report those comparisons as unavailable.

## Source follow-ups

- For Smith's three 619 °C gas–assay pairs, use the validated `ACR_C`
  record, constrain `BCC_A2`, and use the unary graphite reference. Treat
  the pairs as one source and exclude their dependent saturation estimates.
  Keep Darken–Ryba's conditional markers comparison-only.
- Resolve the [Adcock (1937) archive](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Adcock1937-delta-ferrite.md)'s Fig. A temperature conversion and specimen crosswalk.
  Prioritize independent δ–liquid and δ–austenite endpoints and check the
  α-ferrite holdouts. Reopen Cp only with independent calorimetry or
  same-phase enthalpy increments showing reproducible curvature error.
- Recover hotter cementite and dilute liquid volume series. See the
  [Fe–C volume evidence](../../../docs/carbon-molar-volume-sources.md)
  for compression and source overlap.
- Keep oxygen-bearing liquid alloys and vapor outside the condensed
  binary fit. See the [Suzuki handoff](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Suzuki1970-liquid-carbon-oxygen.md#conversion-after-liquid-model-coverage)
  and [C–Fe source checklist](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/future-sources/C-Fe.md#high-temperature-and-invariant-checks).
