"""Render the fixed-coefficient Fe–C baseline review as standalone HTML."""

from base64 import b64encode
from html import escape
import json

from review_bcc_curvature import csv_table, table


def report(output, results, equations, peritectics, means):
    old, new = (results[key] for key in ("old", "new"))
    scores = [[key, value, new["scores_reported_only"][key], new["scores_reported_only"][key]-value]
              for key, value in old["scores_reported_only"].items()]
    names = ("BCC_A2", "FCC_A1", "LIQUID", "GRAPHITE_A9", "CEMENTITE_D011")
    invariants = []
    for label, run in (("Archived Fe", old), ("New Fe", new)):
        for name, node in run["invariants"].items():
            invariants.append([label, name, node["T"] if node else None,
                               *[(node or {}).get("phase_x", {}).get(phase) for phase in names]])
    endpoints = []
    for kind, groups in old["endpoint_RMSE_by_source"].items():
        for source, a in groups.items():
            b = new["endpoint_RMSE_by_source"][kind][source]
            endpoints.append([kind, source, a["n"], a["covered"], b["covered"],
                              a["RMSE_mol_pct"], b["RMSE_mol_pct"]])
    sources = [[name, value, new["reported_only_Q_by_source"][name], new["reported_only_Q_by_source"][name]-value]
               for name, value in old["reported_only_Q_by_source"].items()]
    sources.sort(key=lambda row: abs(row[-1]), reverse=True)
    figures = []
    for path in sorted(output.glob("*.png")):
        caption = escape(path.stem.replace("-", " "))
        image = b64encode(path.read_bytes()).decode("ascii")
        figures.append(f'<figure><img alt="{caption}" src="data:image/png;base64,{image}">'
                       f'<figcaption>{caption}</figcaption></figure>')
    replay = old["historical_draw_replay"]
    (output / "report.html").write_text(f'''<!doctype html><html lang="en"><meta charset="utf-8">
<title>Fe–C MQM: Fe Gibbs baseline swap</title>
<style>body{{max-width:1150px;margin:2em auto;padding:0 1em;font:15px/1.5 system-ui}}
img{{width:100%}}figure{{margin:1em 0}}table{{border-collapse:collapse}}td,th{{border:1px solid #bbb;padding:.3em}}
pre{{white-space:pre-wrap;overflow-wrap:anywhere}}.rows{{overflow:auto;max-height:27em}}</style>
<h1>Fe–C MQM: occupied Fe baseline swap at 101325 Pa</h1>
<p><strong>Previously fitted:</strong> nine binary coefficients carried over from the zero-curvature assessment.
<strong>Imposed:</strong> the complete occupied Fe Gibbs functions in both endmembers of each solid,
the liquid Fe affine offset, VCES = 0, zero BCC interaction, and zero Fe-site vacancy occupancy.
<strong>Checked:</strong> reloaded-XML thermochemistry, weighted residuals, 40 whole-source holdout endpoints,
12 same-source Buckley γ endpoints, and three condensed equilibrium scopes with matched δ/α zooms.
No optimization or new MCMC was performed.</p>
<p>All 603 historical weighted residuals replay within {old['objective_replay_max_abs_term_error']:.3g}.
The historical draw audit copied from the control reproduced {replay['retained']} draws with
maximum absolute log-likelihood error {replay['max_abs_logp_error']:.3g}.
The primary comparison uses 587 reported-data terms at their archived weights. The 16 native ESPEI
driving forces at unknown conjugate compositions are retained only in the historical audit; the compositions remain null.
The 40 + 12 check rows carry no weight in either score.</p>
{table(['Metric', 'Archived Fe', 'New Fe'], [
    ['Reported-data Q (587 terms)', old['Q_reported_only'], new['Q_reported_only']],
    ['Historical Q (603 terms)', old['Q'], new['Q']],
    ['Whole-source endpoint RMSE [mol%-points]', old['holdout_RMSE_mol_pct'], new['holdout_RMSE_mol_pct']],
])}
<h2>Scores and composition errors</h2>
{table(['Block', 'Old Q', 'New Q', 'ΔQ'], scores)}
<details><summary>Reported-data Q by source, ranked by |ΔQ|</summary>
{table(['Source', 'Old Q', 'New Q', 'ΔQ'], sources)}</details>
{table(['Scope', 'Source', 'Rows', 'Old covered', 'New covered', 'Old RMSE [mol%-points]', 'New RMSE [mol%-points]'], endpoints)}
<h2>Invariants</h2>
{table(['Baseline', 'Invariant', 'T [K]', *names], invariants)}
{table(['Evaluated peritectic comparator', 'T [K]', 'xC δ', 'xC γ', 'xC liquid', 'Dataset'],
       [[r['source'], r['T'], *(r['phase_x'][phase] for phase in names[:3]), r['file']] for r in peritectics])}
<p>Withheld Chicco–Thorpe graphite and cementite heating-arrest means: {means['graphite']:.2f} K and
{means['cementite']:.2f} K, a {means['graphite']-means['cementite']:.2f} K separation. The evaluated peritectic
sources above are historical comparisons with shared evidence, rather than independently measured ties.</p>
<h2>Phase diagrams and residual plots</h2>{''.join(figures)}
<h2>Model and objective equations</h2>
<pre>{escape(equations)}
  Solid host replacement at fixed interstitial parameters:
    ΔGφ = (1−xC)(Gocc,new,φ − Gocc,old,φ), J/mol atoms.
  Liquid: Δg0_Fe = −727.3741062036597 + 0.6482366369785901 T, J/mol Fe.
    ΔGliq = (1−xC) Δg0_Fe; pair equilibrium and exchange parameters are unchanged.
</pre>
{table(['Coefficient', 'Frozen value'], list(old['coefficients'].items()))}
<h2>Ranked follow-up</h2><ol>
<li>Finish the Fe-site vacancy sensitivity against the pinned arm. Verify the occupied limit and unary recovery,
then compare peritectic and dilute α boundaries; unary Fe supplies no carbon–vacancy binding constraint.</li>
<li>Resolve the γ–liquid source trade-off before refitting. The retained Chicco–Thorpe 1982 and Ruer–Goerens
endpoints move in opposite directions. Judge any matched coefficient refit on both branches, both eutectics,
the whole-source holdouts, and the withheld γ checks.</li>
<li>Improve independent δ and liquid evidence. The peritectic remains below the revised Elliott–Benz range.
Seek independent δ–liquid and δ–γ limits and direct mixing calorimetry, alloy-liquid heat capacity, and off-eutectic
liquid–cementite data before adding more model terms.</li></ol>
<h2>Replay and source rows</h2>
<pre>{escape((output / 'settings.json').read_text())}</pre>
{''.join(csv_table(path) for path in sorted(output.glob('*.csv')))}
</html>''', encoding="utf-8")
