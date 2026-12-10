"""Add fixed Fe and cementite pressure work to the pinned Fe–C objective."""

import argparse
from collections import Counter
from html import unescape
from importlib.metadata import version
import json
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np
from pycalphad import Database, Model, Workspace, calculate, variables as v
from symengine import Lambdify, Symbol, exp, sympify

from review_bcc_curvature import digest, snapshot, write_csv, write_json
from review_fe_baseline import bind_export, compare_rows


P_REF = 101325.
SOLIDS = ("BCC_A2", "FCC_A1")
LIQUID, CEMENTITE, GRAPHITE = "LIQUID", "CEMENTITE_D011", "GRAPHITE_A9"
COMPONENTS = ["C", "FE", "VA"]
PARENT_HASH = "209e88e0a0d9ddb4f7e50b12cb9844f3e00910e7555738a3f9eaa5809e1b6ddd"
ARCHIVE = Path("inputs/joint-008-bcc-curvature/inputs/joint-007-delta")
SOURCES = {
    phase: ("e77c03a", f"datasets/1-unary/Fe/volume/FE-VOLUME_MODEL_V0-{phase}-Lu2005-pressure-table-1.json")
    for phase in (*SOLIDS, LIQUID)
} | {
    CEMENTITE: ("975d6f4", "datasets/2-binary/C-Fe/volume/C-FE-VM-CEMENTITE_D011-Schneider2007-table-3.json"),
}


def snapshot_volumes(repo, output):
    from espei.datasets import load_datasets

    volumes, sources = {}, {}
    for phase, (revision, relative) in SOURCES.items():
        data = subprocess.check_output(["git", "-C", str(repo), "show", f"{revision}:{relative}"])
        path = output / "inputs" / "volume-sources" / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        doc, = load_datasets([path], include_disabled=True)
        assert doc["disabled"] and doc["phases"] == [phase]
        value = doc["values"][0][0][0]
        if phase == CEMENTITE:
            assert doc["output"] == "VM" and doc["source"]["units"] == "m^3/mol atoms"
            assert doc["solver"]["sublattice_site_ratios"] == [3, 1]
            assert doc["solver"]["sublattice_configurations"] == [["FE", "C"]]
            volumes[phase] = (4 * value, None)
        else:
            terms = doc["source"]["parameters_si"]
            assert doc["output"] == "VOLUME_MODEL_V0" and value == terms["V0"]
            volumes[phase] = (value, terms["VA"].replace("^", "**"))
        sources[relative] = {"revision": revision, "sha256": digest(path)}
    write_json(output / "volume-sources.json", sources)
    return volumes


def export_volume(parent, destination, volumes, coefficients=None):
    from liquid import parameter
    from lxml import etree
    from pycalphad_xml.parser import this_dir

    root = ET.parse(parent).getroot()
    for name, value in (coefficients or {}).items():
        root.find(f"Expr[@id='{name}']").text = repr(float(value))
    for phase, (v0, va) in volumes.items():
        node = root.find(f"Phase[@id='{phase}']")
        if phase == LIQUID:
            # The MQM model has no native volume contribution. The Fe MQMG
            # weight is the bulk Fe mole fraction for this spectator-VA model.
            (record,) = [p for p in node.findall("Parameter[@type='MQMG']")
                         if p.find("ConstituentArray/Site/Constituent[@refid='FE']") is not None]
            intervals = record.findall("Interval")
            assert len(intervals) == 2 and not record.text.strip()
            for interval in intervals:
                interval.text = f"({interval.text})+{v0!r}*exp({va})*(P-101325)"
        else:
            sites = [("FE",), ("C" if phase == CEMENTITE else "VA",)]
            kinds = {"V0": repr(v0)}
            if va is not None:
                kinds["VA"] = va
            for kind, expression in kinds.items():
                assert node.find(f"Parameter[@type='{kind}']") is None
                ET.SubElement(parameter(node, kind, sites, expression), "Order").text = "0"
    ET.indent(root)
    ET.ElementTree(root).write(destination, encoding="utf-8", xml_declaration=True)
    etree.RelaxNG(etree.parse(this_dir / "database.rng")).assertValid(etree.parse(destination))
    return Database(destination)


class PressureWork:
    """Pressure increments from the reloaded export, independent of fitted coefficients."""

    def __init__(self, db, volumes):
        x = Symbol("XCARBON")
        pure_liquid = Model(db, ["FE", "VA"], LIQUID)
        self.liquid_fe = Lambdify([v.T], [
            pure_liquid.GM.diff(v.P).xreplace(dict.fromkeys(pure_liquid.site_fractions, 1))
        ], cse=True)
        self.functions = {}
        for phase in (*SOLIDS, LIQUID, CEMENTITE, GRAPHITE):
            if phase == LIQUID:
                v0, va = volumes[phase]
                volume = (1-x)*v0*exp(sympify(va).subs({Symbol("T"): v.T}))
            else:
                model = Model(db, COMPONENTS, phase)
                sites = dict.fromkeys(model.site_fractions, 1)
                if phase in SOLIDS:
                    ratio = db.phases[phase].sublattices[1]
                    y = x / (ratio * (1 - x))
                    sites.update({v.Y(phase, 1, "C"): y, v.Y(phase, 1, "VA"): 1-y})
                volume = model.GM.diff(v.P).xreplace(sites)
            assert volume.free_symbols <= {v.T, x}, (phase, volume.free_symbols)
            slope = volume.diff(x)
            self.functions[phase] = Lambdify([v.T, x], [
                volume, volume + (1-x)*slope, volume - x*slope,
            ], cse=True)

    def increment(self, phase, t, x, p):
        """Return ΔGM, ΔμC, ΔμFe; for line compounds only ΔGM is defined."""
        t, x, p = np.broadcast_arrays(t, x, p)
        values = self.functions[phase](np.column_stack((t.ravel(), x.ravel())))
        return (values * (p.ravel() - P_REF)[:, None]).reshape((*t.shape, 3))

    def bind(self, objective):
        """Keep the archived residual assembly, scales, reference conventions and masking."""
        ambient_activity = objective.raw_activity
        ambient_browning = objective.raw_browning
        ambient_zpf = objective.stoichiometric_zpf
        corrections = np.zeros(len(objective.activity))
        for phase, indices in objective.activity_groups.items():
            rows = [objective.activity[i] for i in indices]
            t, x, p = (np.array([r[key] for r in rows]) for key in ("T", "x", "P"))
            fe = np.array([row["component"] == "FE" for row in rows])
            reference = np.zeros(len(rows))  # Graphite has no pressure term in this export.
            assert not fe.any() or phase == LIQUID
            if fe.any():
                reference[fe] = self.liquid_fe(t[fe]).ravel() * (p[fe] - P_REF)
            corrections[indices] = self.increment(phase, t, x, p)[np.arange(len(rows)), 1+fe] - reference

        t, p = (np.array([r[key] for r in objective.browning]) for key in ("T", "P"))
        formation = (self.increment(CEMENTITE, t, .25, p)[:, 0]
                     - .75*self.increment("BCC_A2", t, 0., p)[:, 0]
                     - .25*self.increment(GRAPHITE, t, 1., p)[:, 0])

        def stoichiometric_zpf(doc, params):
            original = ambient_zpf(doc, params)
            partner, = set(doc["phases"]) & {GRAPHITE, CEMENTITE}
            solution, = set(doc["phases"]) - {partner}
            t, p = doc["conditions"]["T"], doc["conditions"]["P"]
            x = [values[0] for region in doc["values"] for phase, _, values in region if phase == solution]
            partner_x = 1. if partner == GRAPHITE else .25
            _, mu_c, mu_fe = self.increment(solution, t, x, p).T
            energy = self.increment(partner, t, partner_x, p)[:, 0]
            delta = partner_x*mu_c + (1-partner_x)*mu_fe - energy
            return original + np.array([shift if vertex[0] == partner else 0.
                                        for region, shift in zip(doc["values"], delta, strict=True)
                                        for vertex in region])

        objective.raw_activity = lambda params: ambient_activity(params) + corrections
        objective.raw_browning = lambda params: ambient_browning(params) + formation
        objective.stoichiometric_zpf = stoichiometric_zpf


def verify_pressure(parent, db, work, volumes, ambient, params):
    """Check absolute fast/native parity and pressure increments at fixed bulk composition."""
    for phase, (v0, va) in volumes.items():
        components = COMPONENTS if phase == CEMENTITE else ["FE", "VA"]
        prop = "VM" if phase != LIQUID else "GM"
        for t in (199.99, 200., 200.01, 1200., 1823.15, 2200.):
            # Evaluate the published VA independently of the loaded model.
            volume = (v0 / 4 if va is None else v0*np.exp(float(sympify(va).subs({Symbol("T"): t}))))
            native = calculate(db, components, phase, T=t, P=[P_REF, 1e6], output=prop)[prop].values
            if phase == LIQUID:
                native = np.diff(native.ravel()) / (1e6 - P_REF)
            np.testing.assert_allclose(native, volume, rtol=2e-8, atol=0.)
    carbon = [calculate(d, ["C", "VA"], LIQUID, T=[1200., 1823.15, 2200.], P=[P_REF, 1e6]).GM.values
              for d in (parent, db)]
    np.testing.assert_allclose(*carbon, rtol=0, atol=1e-9)

    probes = (
        ("BCC_A2", 1450., .001), ("FCC_A1", 1450., .04),
        (LIQUID, 1823.15, .08), (LIQUID, 2200., .25), (CEMENTITE, 1200., .25),
    )
    rows = []
    for phase, t, x in probes:
        props = ["GM"] if phase == CEMENTITE else ["GM", v.MU("C"), v.MU("FE")]
        for p in (0.0073327, 100000., P_REF, 1e6):
            conditions = {v.T: t, v.P: p, v.N: 1.}
            if phase != CEMENTITE:
                conditions[v.X("C")] = x
            if phase == CEMENTITE:
                base, loaded = [calculate(d, COMPONENTS, phase, T=t, P=p).GM.values.ravel()
                                for d in (parent, db)]
            else:
                base, loaded = [np.array(Workspace(d, COMPONENTS, [phase], conditions).get(*props))
                                for d in (parent, db)]
            shift = work.increment(phase, t, x, p)[:len(props)]
            predicted = ambient.evaluate(phase, t, x, params)[:len(props)] + shift
            np.testing.assert_allclose(loaded-base, shift, rtol=0, atol=2e-7)
            np.testing.assert_allclose(loaded, predicted, rtol=0, atol=1e-3)
            rows.append({"phase": phase, "T_K": t, "P_Pa": p, "x_C": x, "delta_GM_J_per_mol_atoms": shift[0],
                         "max_increment_error": float(np.max(abs(loaded-base-shift))),
                         "max_absolute_error": float(np.max(abs(loaded-predicted)))})
    return rows


def verify_cementite_residual(db, objective, params):
    """Probe the actual tangent residual with one retained tie at a synthetic pressure."""
    doc = next(doc for _, doc, native in objective.zpf["zpf"] if native is None and CEMENTITE in doc["phases"])
    region = doc["values"][0]
    (phase, _, (x,)), = [vertex for vertex in region if vertex[0] != CEMENTITE]
    t, p = doc["conditions"]["T"][0], 1e6
    conditions = doc["conditions"] | {"T": [t], "P": p}
    probe = doc | {"values": [region], "conditions": conditions}
    residuals = objective.stoichiometric_zpf(probe, params)
    workspace = Workspace(db, COMPONENTS, [phase], {v.T: t, v.P: p, v.N: 1., v.X("C"): x})
    mu_c, mu_fe = workspace.get(v.MU("C"), v.MU("FE"))
    g = calculate(db, COMPONENTS, CEMENTITE, T=t, P=p).GM.values.item()
    driving_force = .25*mu_c + .75*mu_fe - g
    expected = [driving_force if name == CEMENTITE else 0. for name, _, _ in region]
    np.testing.assert_allclose(residuals, expected, rtol=0, atol=1e-3)
    return {"solution": phase, "T_K": t, "P_Pa": p, "x_C": x,
            "native_J_per_mol_atoms": float(driving_force),
            "max_abs_residual_error_J_per_mol_atoms": float(np.max(abs(residuals-expected)))}


def report(output, parent, result):
    parent_html = (parent / "report.html").read_text()
    ambient = unescape(parent_html.split("<h2>Model and objective equations</h2>", 1)[1]
                      .split("<pre>", 1)[1].split("</pre>", 1)[0])
    fitted = result.get("refit")
    status = ("The optional deterministic refit used the 587 reported-data terms, starting at "
              "the reviewed coefficients; see `results.json` for both coefficient vectors and solver "
              "diagnostics." if fitted else "The reviewed coefficients were held fixed. No optimization was performed.")
    (output / "report.md").write_text(f"""# Fe–C: fixed molar-volume contributions

{status}

| Objective | Parent | Pressure replay |
|---|---:|---:|
| Reported data (587 terms) | {result['parent_Q_reported']:.12g} | {result['pressure_Q_reported']:.12g} |
| Historical audit (603 terms) | {result['parent_Q_historical']:.12g} | {result['pressure_Q_historical']:.12g} |

The 16 historical driving forces at unknown conjugate compositions are
retained for replay, with no imputed endpoints. The 40 whole-source holdouts
and 12 same-source γ checks have zero fitting weight. The 86 fitted composition
endpoints, the holdouts and γ checks are at 101325 Pa. `objective-terms.csv`
records each observation's pressure, original denominator and both residuals.
`pressure-probes.csv` compares the reloaded XML with the fast objective at
fixed bulk compositions, including non-reference pressures for cementite.
The duplicate-key warning on the two inherited MQMX exchange records is
unchanged; both records retain their distinct exchange exponents.

## Equations and scope

The parent and derivative use the same ambient Gibbs and residual equations:

```text
{ambient.strip()}
```

For the derivative add `(P - 101325) V(T,x)` to `GM` in J/mol atoms,
with `P` in Pa, `T` in K, `x` the bulk atomic fraction of C and `V` in
m³/mol atoms:

- BCC and FCC: `y = 1 - x/(r (1-x))`, where `r` is the C/VA sublattice
  ratio (3 and 1, respectively), and `V = (1-x) y V0 exp(y VA(T))`.
- MQM liquid: `V = (1-x) V0 exp(VA(T))`. Add the pure Fe term to each
  existing Fe:VA `MQMG` interval and retain the same relaxed pair model.
- Cementite: `V = V0/4 = 5.847e-6` at `x = 1/4`, from Schneider–Inden,
  Table 3, with no reported measurement T or P.
- Graphite: `V = 0` for this correction because there is no supplied volume model.

The fixed `V0`/`VA` values are in `results.json` and the exact source JSON
records and revisions in `volume-sources.json`. These are linear pressure
increments for the existing model ranges; the off-reference probes test
the implementation and are not a high-pressure calibration. The Lu
source reference is 100000 Pa; 101325 Pa is the energy reference of this
implementation. There is no compression, magnetic volume, C endmember
volume or Fe–C excess-volume model.

For solution phases, the changes in μC and μFe are `(P - 101325)` times
`V + (1-x) ∂V/∂x` and `V - x ∂V/∂x`, respectively. Subtract the
pure-reference increment at the row pressure in activity and formation
residuals; in particular the MQM Fe contribution to μFe cancels in Fe
activity against pure liquid Fe. Native ESPEI ZPF uses the reloaded export
at the observation pressure. The stoichiometric tangent adds
`x_partner ΔμC + (1-x_partner) ΔμFe - ΔGM_partner`.
The solved composition endpoints and archived holdout solver are scoped
to 101325 Pa.

## Next assessment change

The pressure term is zero at the retained cementite and composition
endpoints. The first test of pressure-dependent fit quality should use
independent off-reference phase boundary or volume data, with a
whole-source holdout, and check the same ambient eutectics and dilute
solid solvi. The Scheil FCC activity rows alone cannot identify a
cementite pressure model.
""")


def run(parent, datasets, output, optimize):
    from librecalphad_databases.validation import check_integrity

    if digest(parent / "manifest.json") != PARENT_HASH:
        raise ValueError("Expected the reviewed pinned joint-009-fe-baseline manifest")
    if output.is_relative_to(parent) or output.is_relative_to(datasets):
        raise ValueError("Place the derivative outside the input directories")
    output.mkdir()
    marker = output / ".incomplete"
    marker.touch()
    parent_copy = output / "inputs" / "joint-009-fe-baseline"
    snapshot(parent, parent_copy)
    assert digest(parent_copy / "manifest.json") == PARENT_HASH
    for name in ("fit_pressure.py", "review_bcc_curvature.py", "review_fe_baseline.py"):
        copyfile(Path(__file__).with_name(name), output / "inputs" / name)
    volumes = snapshot_volumes(datasets, output)

    # The verified archive includes executable assessment code with local imports.
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(parent_copy / ARCHIVE))
    from evaluate_mqm import engines
    from fit_delta import Trial, restricted_ties, vector, verify_parent
    from fit_mqm import csv_rows

    verify_parent()
    refit, assess, review = engines()
    from fit import zpf_inputs

    trial = Trial()
    archived = json.loads((parent_copy / "results.json").read_text())["new"]
    start = vector(trial, archived)
    params = trial.full(start)
    source_xml = parent_copy / "Fe-C.xml"
    parent_db = Database(source_xml)
    db = export_volume(source_xml, output / "Fe-C.xml", volumes)
    integrity = check_integrity(db)
    assert integrity == check_integrity(parent_db) == [
        "('LIQUID', (('C', 'FE'), ('VA', 'VA')), 'MQMX', None, ''): 2 duplicate parameter records"
    ]
    assert parent_db.symbols == db.symbols and parent_db.phases == db.phases
    bind_export(trial, parent_db, params)
    ambient = trial.residuals(start)
    saved_terms = csv_rows(parent_copy / "new-objective-terms.csv")
    np.testing.assert_allclose(ambient, [float(r["scaled_residual"]) for r in saved_terms], rtol=0, atol=1e-8)
    included = np.array([r["scored_reported_only"] == "True" for r in saved_terms])
    assert len(ambient) == 603 and included.sum() == 587
    objective = trial.objective
    work = PressureWork(db, volumes)
    write_csv(output / "pressure-probes.csv", verify_pressure(parent_db, db, work, volumes, objective.model, params))

    entries = [entry for group in objective.zpf.values() for entry, _, _ in group]
    objective.zpf = zpf_inputs(db, entries, params)
    objective.verify_native_hyperplanes(params)
    work.bind(objective)
    pressure = trial.residuals(start)
    assess.write_rows = lambda name, rows: write_csv(output / name, rows)
    retained = assess.retained_evidence(trial.parent, {"pressure": params})
    compare_rows(retained, csv_rows(parent_copy / "new-retained-rows.csv"),
                 ("source", "file", "row", "phase", "T", "P", "kind", "x_observed", "observation", "sigma"))
    comp = csv_rows(parent_copy / "training-composition.csv")
    gamma = csv_rows(parent_copy / "gamma-checks.csv")
    held = csv_rows(parent_copy / "new-holdout-rows.csv")
    compare_rows(trial.parent.rows + trial.rows, comp, ("file", "phase", "row", "T", "x_observed"))
    np.testing.assert_array_equal(np.r_[trial.parent.scales, trial.scales], [float(r["sigma_effective"]) for r in comp])
    if any(float(row["P"]) != P_REF for row in comp + held + gamma):
        raise ValueError("The archived common-tangent and holdout solvers require 101325 Pa")
    pressures = np.array([float(r["P"]) for r in retained + comp])
    np.testing.assert_allclose(pressure[pressures == P_REF], ambient[pressures == P_REF], rtol=0, atol=1e-9)
    off_reference = Counter()
    for row, delta in zip(retained, (pressure-ambient)[:len(retained)], strict=True):
        if row["P"] == P_REF:
            continue
        off_reference[row["source"]] += 1
        if row["kind"] == "FE activity":
            np.testing.assert_allclose(delta, 0., atol=1e-12, rtol=0)
        else:
            assert row["source"] == "FCC Scheil 1961" and delta != 0.
    assert off_reference == {"FCC Scheil 1961": 46, "Liquid Ueda Fe activity": 21}
    write_csv(output / "objective-terms.csv", [
        r | {"P_Pa": p, "replayed_residual": a, "pressure_residual": b, "delta_residual": b-a}
        for r, p, a, b in zip(saved_terms, pressures, ambient, pressure, strict=True)
    ])
    zpf = csv_rows(refit.PARENT / "zpf.csv")
    holdouts = assess.holdout_evidence(zpf, trial, {"pressure": params}, {"pressure": db})
    compare_rows(holdouts, held, ("group", "file", "row", "phase", "T", "P", "x_obs"))
    np.testing.assert_allclose([r["x_pressure"] for r in holdouts], [float(r["x_new"]) for r in held],
                               rtol=0, atol=2e-7)
    native_delta = restricted_ties(refit, db, trial.pair, trial.temperatures, trial.observed)
    np.testing.assert_allclose(trial.tangent.solve(params), native_delta, atol=2e-7, rtol=0)
    gamma_ties = refit.solution_endpoints(db, [refit.FCC, refit.LIQ],
                                         sorted({float(r["T"]) for r in gamma}), P_REF,
                                         [float(r["x_observed"]) for r in gamma])
    np.testing.assert_allclose([gamma_ties[float(r["T"])][r["phase"]] for r in gamma],
                               [float(r["prediction_new"]) for r in gamma], atol=2e-7, rtol=0)
    result = {
        "parent_Q_reported": float(sum(ambient[included]**2)),
        "pressure_Q_reported": float(sum(pressure[included]**2)),
        "parent_Q_historical": float(ambient @ ambient), "pressure_Q_historical": float(pressure @ pressure),
        "replay_coefficients": archived["coefficients"], "volumes_V0_VA": volumes,
        "off_reference_rows": dict(off_reference), "integrity": integrity,
        "cementite_tangent_pressure_probe": verify_cementite_residual(db, objective, params),
        "gamma_tangent_max_abs_x_C": trial.parent.verify_tangent(params, db),
        "versions": {name: version(name) for name in ("pycalphad", "pycalphad-xml", "espei", "numpy", "scipy")},
    }
    if optimize:
        from scipy.optimize import least_squares
        from types import SimpleNamespace

        def residuals(free):
            return trial.residuals(free)[included]

        problem = SimpleNamespace(residuals=residuals)
        fit = least_squares(residuals, start, jac=lambda free: refit.finite_difference(problem, free), **refit.SETTINGS)
        fitted_params = trial.full(fit.x)
        coefficients = refit.coefficients(fitted_params)
        result["refit"] = {
            "success": bool(fit.success), "message": fit.message, "status": int(fit.status),
            "evaluations": fit.nfev, "jacobian_evaluations": fit.njev, "Q_reported": 2*fit.cost,
            "coefficients": coefficients, "settings": refit.SETTINGS,
            "parameter_scales": refit.coefficients(refit.SCALE),
        }
        if not fit.success:
            write_json(output / "results.json", result)
            raise RuntimeError(fit.message)
        fitted = export_volume(source_xml, output / "Fe-C-refit.xml", volumes, coefficients)
        result["refit"]["gamma_tangent_max_abs_x_C"] = trial.parent.verify_tangent(fitted_params, fitted)
        np.testing.assert_allclose(trial.tangent.solve(fitted_params),
                                   restricted_ties(refit, fitted, trial.pair, trial.temperatures, trial.observed),
                                   atol=2e-7, rtol=0)
        assess.write_rows = lambda name, rows: write_csv(output / f"refit-{name}", rows)
        assess.holdout_evidence(zpf, trial, {"refit": fitted_params}, {"refit": fitted})
    from review_bcc_curvature import map_curves

    # Recalculate all three diagram scopes from the reloaded exports at the
    # same reference pressure as the archived experimental endpoints.
    for key, database in [("pressure", db)] + ([("refit", fitted)] if optimize else []):
        mapped = {scope: map_curves(refit, database, phases)[1] for scope, phases in assess.SCOPES.items()}
        result[key + "_maps"] = mapped
        invariants = review.identify_invariants({scope: data["invariants"] for scope, data in mapped.items()})
        result[key + "_invariants"] = invariants
        if key == "pressure":
            for name, expected in archived["invariants"].items():
                assert (invariants[name] is None) == (expected is None)
                if expected is not None:
                    np.testing.assert_allclose(invariants[name]["T"], expected["T"], rtol=0, atol=.015)
    write_json(output / "results.json", result)
    report(output, parent_copy, result)
    write_json(output / "manifest.json", {
        "completion_status": "complete", "installed": False, "optimized": optimize,
        "parent_manifest_sha256": PARENT_HASH,
        "files": {p.relative_to(output).as_posix(): {"sha256": digest(p)}
                  for p in sorted(output.rglob("*")) if p.is_file() and p != marker},
    })
    marker.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent", required=True, type=Path, help="Reviewed joint-009-fe-baseline bundle")
    parser.add_argument("--datasets", required=True, type=Path, help="ESPEI-datasets Git checkout")
    parser.add_argument("--output", required=True, type=Path, help="New detached output directory")
    parser.add_argument("--refit", action="store_true", help="Also refit binary coefficients to reported data")
    args = parser.parse_args()
    run(args.parent.resolve(), args.datasets.resolve(), args.output.resolve(), args.refit)
