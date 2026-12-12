"""Verify the detached joint-013 live transfer before replacing LC-steels."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
from shutil import copyfile

import numpy as np
from pycalphad import Database, Model, Workspace, calculate, variables as v
from scipy.optimize import root
from symengine import Lambdify

from fit_lobo_weights import map_export
from librecalphad_databases.validation import check_integrity
from review_ferrite_benchmark import gustafson_map
from review_ferrite_sources import GUSTAFSON_HASH
from stage_joint013 import (
    BCC, CEMENTITE, COMPONENTS, FCC, GRAPHITE, LIQUID, P_REF, SELECTED, SELECTED_HASH,
    digest, liquid_pairs, write_csv, write_json,
)


PROPERTIES = ("GM", "HM", "SM", "CPM")
SCOPES = {
    "graphite": (BCC, FCC, LIQUID, GRAPHITE),
    "cementite": (BCC, FCC, LIQUID, CEMENTITE),
    "all": (BCC, FCC, LIQUID, GRAPHITE, CEMENTITE),
}
LABELS = {"selected": "Joint-013 seed", "atmospheric": "Vacancy-enabled transfer",
          "export": "Live-form XML with volumes", "gustafson": "Gustafson (1985)"}
STYLES = {"selected": "--", "atmospheric": ":", "export": "-", "gustafson": "-."}


def check_properties(prior, selected, atmospheric, exported, knot):
    rows = []
    assert exported.symbols.keys() >= prior.symbols.keys()
    assert all(exported.symbols[key] == value for key, value in prior.symbols.items())
    for key in ("elements", "species", "refstates"):
        assert getattr(exported, key) == getattr(prior, key)
    for name in (GRAPHITE, "GAS", "DIAMOND_A4"):
        assert exported.phases[name] == prior.phases[name]
        assert ([r for r in exported._parameters.all() if r["phase_name"] == name]
                == [r for r in prior._parameters.all() if r["phase_name"] == name])

    temperatures = [68., 199.99, 200., 200.01, 298.15, 1042.28, 1042.29, 1200.,
                    1666.3, 1809.15, 1811., 3133.345, 4795.05, 6000.]
    for phase, element in ((BCC, "FE"), (FCC, "FE"), (LIQUID, "FE"), (LIQUID, "C")):
        components = [element, "VA"]
        for pressure in (100000., P_REF, 1e6):
            points = [[1.]]
            if phase in (BCC, FCC):
                # The ordered sites are Fe, metal vacancy, interstitial vacancy.
                points = [[1., 0., 1.], [.99995, .00005, 1.]]
            for prop in PROPERTIES:
                values = [calculate(db, components, phase, T=temperatures, P=pressure,
                                    points=points, output=prop)[prop].values for db in (prior, exported)]
                error = np.max(abs(values[0]-values[1])).item()
                np.testing.assert_allclose(*values, rtol=0, atol=2e-6 if prop in ("GM", "HM") else 2e-9)
                rows.append({"comparison": "prior to export", "phase": phase, "state": element,
                             "pressure_Pa": pressure, "property": prop, "max_error": error})
    for phase, carbon in ((BCC, .003), (FCC, .035), (LIQUID, .083), (CEMENTITE, .25)):
        temperatures = [300., knot-.01, knot+.01, 489.99, 490.01, 599.99, 600., 600.01, 1200., 1770.]
        if phase == LIQUID:
            points = liquid_pairs(atmospheric, temperatures, [carbon]*len(temperatures))
        elif phase == CEMENTITE:
            points = [[1., 1.]]
        else:
            y = carbon / (float(exported.phases[phase].sublattices[1])*(1-carbon))
            points = [[1., 0., y, 1-y], [.99995, .00005, y, 1-y]]
        for prop in PROPERTIES:
            values = [calculate(db, COMPONENTS, phase, T=temperatures, P=P_REF,
                                points=points, output=prop)[prop].values for db in (atmospheric, exported)]
            error = np.max(abs(values[0]-values[1])).item()
            np.testing.assert_allclose(*values, rtol=0, atol=2e-7)
            rows.append({"comparison": "volume only", "phase": phase, "state": carbon,
                         "pressure_Pa": P_REF, "property": prop, "max_error": error})
            if phase in (BCC, FCC, CEMENTITE):
                occupied = [points[0][:1]+points[0][2:]] if phase in (BCC, FCC) else points
                original, transferred = [
                    calculate(db, COMPONENTS, phase, T=temperatures, P=P_REF, points=sites,
                              output=prop)[prop].values
                    for db, sites in ((selected, occupied), (exported, points[:1]))
                ]
                np.testing.assert_allclose(original, transferred, rtol=0, atol=2e-6)
    return rows


def check_volumes(exported, rows):
    verified = []
    for phase in (FCC, LIQUID, CEMENTITE):
        model = Model(exported, COMPONENTS, phase)
        data = [row for row in rows if row["phase"] == phase and row["prediction_cm3_per_mol_atoms"]]
        t, p, x, predicted = (np.array([float(row[key]) for row in data]) for key in
                             ("T_K", "P_Pa", "x_C", "prediction_cm3_per_mol_atoms"))
        if phase == LIQUID:
            points = liquid_pairs(exported, t, x)
        elif phase == FCC:
            points = np.column_stack((np.ones_like(t), np.zeros_like(t), x/(1-x), 1-x/(1-x)))
        else:
            points = np.ones((len(t), 2))
        args = [v.T, v.P, *model.site_fractions]
        states = np.column_stack((t, p, points))
        derivative = Lambdify(args, model.GM.diff(v.P))(states)
        if phase != LIQUID:
            native = Lambdify(args, model.VM)(states)
            np.testing.assert_allclose(native, derivative, rtol=0, atol=1e-13)
        np.testing.assert_allclose(derivative*1e6, predicted, rtol=0, atol=1e-7)
        for row, point, value in zip(data, points, derivative, strict=True):
            verified.append(row | {"native_cm3_per_mol_atoms": value*1e6, "site_fractions": list(point)})

    # Test the derivative of the relaxed liquid, including pair re-equilibration.
    t, x, p = 1823.15, .083, 1e6
    ws = Workspace(exported, COMPONENTS, [LIQUID], {v.T: t, v.P: p, v.X("C"): x, v.N: 1.})
    model = Model(exported, COMPONENTS, LIQUID)
    sites = [float(value) for value in ws.get(*model.site_fractions)]
    analytic = Lambdify([v.T, v.P, *model.site_fractions], model.GM.diff(v.P))([t, p, *sites]).item()

    def energy(pressure):
        ws.conditions[v.P] = pressure
        return float(ws.get("GM"))

    step = 10000.
    finite_difference = (energy(p+step)-energy(p-step))/(2*step)
    np.testing.assert_allclose(finite_difference, analytic, rtol=0, atol=1e-12)
    return verified


def peritectic(database):
    t0, x0 = 1770.15, np.array([.00329, .00717, .02156])
    spaces = [Workspace(database, COMPONENTS, [phase], {v.P: P_REF, v.N: 1.})
              for phase in (BCC, FCC, LIQUID)]

    def residual(z):
        mu = []
        for ws, x in zip(spaces, x0+z[:3]/10, strict=True):
            ws.conditions.update({v.T: t0+100*z[3], v.X("C"): x})
            mu.append(ws.get(v.MU("C"), v.MU("FE")))
        return np.diff(mu, axis=0).ravel()/1000

    solution = root(residual, np.zeros(4))
    assert np.max(np.abs(solution.fun)) < 1e-7
    return np.r_[t0+100*solution.x[3], 100*(x0+solution.x[:3]/10)]


def diagrams(output, paths, styles_dir, workers):
    from matplotlib import pyplot as plt
    from matplotlib.patches import Rectangle
    from scipy.spatial import cKDTree

    evidence = {}
    with ProcessPoolExecutor(workers) as pool:
        jobs = {(scope, key): pool.submit(gustafson_map if key == "gustafson" else map_export,
                                         path, styles_dir, phases)
                for scope, phases in SCOPES.items() for key, path in paths.items()}
        for scope in SCOPES:
            mapped = {key: jobs[scope, key].result() for key in paths}
            before, after = (mapped[key][0] for key in ("atmospheric", "export"))
            # Compare maps in both directions with the mapper's nominal step
            # units. Exact invariant parity is checked with a separate root.
            distances = []
            for color in {curve[2] for curve in before} | {curve[2] for curve in after}:
                clouds = [np.concatenate([np.column_stack([np.asarray(x)/.001, np.asarray(t)/4])
                                          for x, t, c in curves if c == color])
                          for curves in (before, after)]
                distances.extend(cKDTree(b).query(a)[0].max().item()
                                 for a, b in (clouds, clouds[::-1]))
            assert max(distances) < 1e-3, (scope, max(distances))
            reference, pressure = (mapped[key][1] for key in ("atmospheric", "export"))
            assert reference["numbered_composition_sets"] == pressure["numbered_composition_sets"]
            for a, b in zip(reference["invariants"], pressure["invariants"], strict=True):
                assert a["phase_x"].keys() == b["phase_x"].keys()
                np.testing.assert_allclose(a["T"], b["T"], atol=2e-5, rtol=0)
                np.testing.assert_allclose(
                    list(a["phase_x"].values()), [b["phase_x"][key] for key in a["phase_x"]],
                    atol=2e-8, rtol=0,
                )
            evidence[scope] = {key: data for key, (_, data) in mapped.items()}
            evidence[scope]["pressure_map_max_separation_in_step_units"] = max(distances)
            fig, axes = plt.subplots(1, 3, figsize=(13, 4.5), layout="constrained")
            limits = ((0, 28, 630, 1880), (0, 3.5, 1660, 1820), (0, .2, 800, 1130))
            for ax, (xmin, xmax, tmin, tmax), title in zip(
                    axes, limits, ("Overview", "Fe-rich δ and peritectic", "Dilute α-ferrite"), strict=True):
                for key, (curves, _) in mapped.items():
                    ax.plot([], [], color="black", ls=STYLES[key], label=LABELS[key])
                    for x, t, color in curves:
                        ax.plot(100*np.array(x), t, color=color, ls=STYLES[key], lw=1.1)
                ax.set(xlim=(xmin, xmax), ylim=(tmin, tmax), xlabel="Carbon [at.%]", title=title)
            for left, right, low, high in limits[1:]:
                axes[0].add_patch(Rectangle((left, low), right-left, high-low, fill=False, ls=":"))
            axes[0].set_ylabel("Temperature [K]")
            axes[0].legend(fontsize=7)
            fig.savefig(output / f"diagram-{scope}.png", dpi=160)
            plt.close(fig)
    return evidence


def write_report(output, fit, verified, ties, maps):
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), layout="constrained")
    for name, ax in zip((FCC, LIQUID, CEMENTITE), axes, strict=True):
        datasets = {}
        for row in verified:
            if row["phase"] == name:
                datasets.setdefault(float(row["x_C"]), []).append(row)
        for color, (x, group) in enumerate(sorted(datasets.items())):
            group.sort(key=lambda row: float(row["T_K"]))
            t = [float(row["T_K"]) for row in group]
            color = f"C{color % 10}"
            ax.plot(t, [float(row["baseline_cm3_per_mol_atoms"]) for row in group], color=color, ls=":")
            ax.plot(t, [row["native_cm3_per_mol_atoms"] for row in group], color=color)
            ax.scatter(t, [float(row["observed_cm3_per_mol_atoms"]) for row in group], color=color,
                       s=10, label=f"{100*x:.2f}")
        ax.set(title=name, xlabel="Temperature [K]", ylabel="Volume [cm³/mol atoms]")
        ax.legend(title="at.% C", ncols=2, fontsize=7)
    fig.savefig(output / "volume.png", dpi=170)
    plt.close(fig)

    vf = fit[FCC]["insertion_v0_cm3_per_mol_formula"]
    vl = fit[LIQUID]["exchange_cm3_per_mol_pairs"]
    a, b, c, d, e = fit[CEMENTITE]["log_volume_coefficients"]
    knot = fit[CEMENTITE]["transition_K"]
    ties_table = "\n".join(
        f"| {LABELS[key]} | " + " | ".join(f"{number:.6f}" for number in tie) + " |"
        for key, tie in ties.items()
    )
    rmse_table = "\n".join(
        f"| {name} | {fit[name]['baseline_rmse_cm3_per_mol_atoms']:.6f} | "
        f"{fit[name]['fit_rmse_cm3_per_mol_atoms']:.6f} |"
        for name in (FCC, LIQUID, CEMENTITE)
    )
    (output / "report.md").write_text(f"""# LC-steels · Joint-013 installation review

The exported XML keeps vacancy-enabled BCC/FCC and the selected joint-013
occupied-site Gibbs energies, with the reviewed stoichiometric cementite and
SUBG liquid. No Gibbs-energy or heat-capacity optimization was performed.

| Model | T [K] | δ [at.% C] | γ [at.% C] | Liquid [at.% C] |
|---|---:|---:|---:|---:|
{ties_table}

The atmospheric endpoints and all three maps are at 101325 Pa. The
vacancy-enabled transfer shifts the vacancy-free joint-013 tie; adding volume
leaves the transferred tie and fixed-site heat capacities unchanged. The
largest pressure-only separation of sampled map boundaries was
{max(row['pressure_map_max_separation_in_step_units'] for row in maps.values()):.3g}
nominal step units (0.001 mole fraction by 4 K). The reloaded diagram comparisons:
[graphite](diagram-graphite.png), [cementite](diagram-cementite.png),
[all condensed phases](diagram-all.png). GAS and DIAMOND_A4 are outside these
matched diagrams. Gustafson uses the unmodified supplied TDB; its volume and
off-reference pressure predictions are unavailable.

## Equations and evidence

The occupied BCC insertion energy per mole C is `GGRAC + VBBH + VBBS*(T-1050)`;
the occupied FCC insertion is `GGRAC + VFCH + VFCS*(T-1250)` with interstitial
interaction `VFCL`. For each solid, `G(VA:C) = G(VA:VA) + r * insertion`,
and the metal-site Fe–vacancy interaction is the existing unary function at
both interstitial endpoints. Here r=3 for BCC and 1 for FCC. This is a fixed
additive extension; no Fe-vacancy/carbon interaction was independently fitted.
The ambient liquid exchange remains `VL0H + VL0S*(T-1823.15) + VL1H*Y_FeFe`
within the C–Fe pair term.

Pressure work is linear in `P-101325` at fixed sites. The formulas below use
K, Pa, and cm³/mol atoms; multiply the volume by 1e−6 to obtain m³/mol
atoms for the Gibbs increment in J/mol atoms.

- **BCC and FCC.** Let f be the metal-site Fe fraction and let y be the
  interstitial C fraction. The volume is
  `f*((1-y)*V0Fe+y*k)*exp(f*(1-y)*VAFe(T))/(f+r*y)`.
  The frozen BCC pair is `V0Fe=7.015`, `VAFe=3.3699e-5*T+8.248e-9*T^2`;
  `k=0` means no fitted BCC carbon term. The frozen FCC pair is `V0Fe=6.721`,
  `VAFe=6.9790e-5*T`, with `k={vf:.15g}` cm³/mol formula in `V0(FE:C)`.
  For the baseline use `k=0`; for the fit and native export use the same
  fitted k. The fit uses f=1. The 44 Ridley–Stuart points span
  1091.15–1462.15 K, 1.47–6.36 at.% C. The 47 Onink states are independent
  comparisons at 1021–1255 K. No temperature-dependent insertion coefficient
  or Fe-vacancy volume was fitted.
- **Liquid.** The frozen Fe factor is
  `VFe(T)=6.857*exp(7.3272e-5*T+5.3155e-9*T^2)`. For bulk carbon fraction x,
  `V=(1-x)*VFe(T) + k*Y_CFe/(2*n)`, with internal pair fractions Y and
  `n=(Y_CC+Y_FeFe)/3+Y_CFe/2`. This is the pressure derivative at the
  equilibrated liquid state. The fitted and exported exchange coefficient
  is `k={vl:.15g}` cm³/mol pairs; the baseline uses `k=0`. The 112
  density-derived molar volumes span 1523.15–1933 K and 0.37–16.58 at.% C.
  The pair contribution vanishes at either pure endpoint; liquid carbon
  still has no assessed volume. SUBG has no native `VM` property.
- **Cementite.** At stoichiometric Fe₃C use `V=exp(a+A(T))`, with
  `a={a:.16g}` (log of the numerical volume in cm³/mol atoms).
  Below `T*={knot:.16g} K`, `A=b*u^3+c*u^4`, `u=T/T*`,
  `b={b:.16g}`, `c={c:.16g}`. From T* through 600 K,
  `A=b+c+d*w+e*w^2`, `w=(T-T*)/100 K`, `d={d:.16g}`, `e={e:.16g}`.
  Above 600 K use the tangent of A at 600 K; this continuation is unvalidated.
  The fitted knot is an effective change in expansion slope, not an estimate
  of the magnetic Curie temperature. `V0=4e-6*exp(a)` is per mole Fe₃C,
  and `VA=A`. The write/reload retains the 490 K Gibbs branch. The
  Schneider–Inden baseline is `V=5.847` with unknown T and P; it is not
  a fit target. The fit uses Wood's 31 Fig. 3(a) points at 4.2–600 K,
  3000 Pa. The CIF refinements and derivative plot are dependent.

FCC and liquid use equal weight per included volume row and minimize
`sum((V_pred-V_obs)^2)` in squared cm³/mol atoms. Cementite uses equal weight
in `sum((ln(V_pred)-ln(V_obs))^2)`, with linear least squares for the five
coefficients at each trial knot and bounded scalar minimization over
440–500 K. No compression or pressure-dependent magnetism was fitted.
The Lu parameter reference is 100000 Pa; the Gibbs reference for the
implemented pressure work is 101325 Pa.

| Phase | Baseline RMSE [cm³/mol atoms] | Fitted RMSE [cm³/mol atoms] |
|---|---:|---:|
{rmse_table}

![Volume evidence: baseline dotted, reloaded fitted lines solid, observations as points](volume.png)

`volume-fit.json` records exact source JSON paths, revisions and hashes,
coefficients, and alloy/source holdouts. `volume-parity.csv` records the
reloaded volume comparisons and model states; `property-parity.csv` checks
the prior and reloaded unaries and the effect of pressure terms on the
atmospheric binary properties. Reported values outside the volume evidence
range are extrapolations. Prioritize independent low-carbon liquid points
and hotter cementite measurements before extending those ranges; check the
alloy/source holdouts and keep the unary Fe volumes and atmospheric ties fixed.
""", encoding="utf-8")


def run(output, gustafson, styles_dir, workers):
    if not (output / ".incomplete").is_file() or (output / "manifest.json").exists():
        raise ValueError("Expected a staged joint-013 transfer awaiting review")
    if digest(gustafson) != GUSTAFSON_HASH or digest(output / SELECTED) != SELECTED_HASH:
        raise ValueError("Unexpected Gustafson benchmark or selected joint-013 XML")
    paths = {"selected": output / SELECTED, "atmospheric": output / "atmospheric.xml",
             "export": output / "LC-steels-thermo.xml", "gustafson": output / "cfe_gus.tdb"}
    copyfile(gustafson, paths["gustafson"])
    prior = Database(output / "prior-LC-steels-thermo.xml")
    db = {key: Database(path) for key, path in paths.items()}
    issues = check_integrity(db["export"])
    if issues:
        raise ValueError("\n".join(issues))
    fit = json.loads((output / "volume-fit.json").read_text())
    with (output / "volume-rows.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    write_csv(output / "property-parity.csv", check_properties(
        prior, db["selected"], db["atmospheric"], db["export"], fit[CEMENTITE]["transition_K"],
    ))
    verified = check_volumes(db["export"], rows)
    write_csv(output / "volume-parity.csv", verified)
    ties = {key: peritectic(database) for key, database in db.items()}
    np.testing.assert_allclose(ties["export"], ties["atmospheric"], rtol=0, atol=2e-7)
    write_json(output / "peritectic.json", {key: tie.tolist() for key, tie in ties.items()})
    maps = diagrams(output, paths, styles_dir, workers)
    write_json(output / "maps.json", maps)
    write_report(output, fit, verified, ties, maps)
    copyfile(Path(__file__), output / Path(__file__).name)
    write_json(output / "manifest.json", {
        "completion_status": "complete", "prior_sha256": fit["prior_sha256"],
        "files": {p.relative_to(output).as_posix(): {"sha256": digest(p)}
                  for p in sorted(output.rglob("*")) if p.is_file() and p.name != ".incomplete"},
    })
    (output / ".incomplete").unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--gustafson", type=Path, required=True)
    parser.add_argument("--diagram-styles", type=Path, required=True,
                        help="Archived assessment directory containing diagrams.py")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    run(args.run.resolve(), args.gustafson.resolve(), args.diagram_styles.resolve(), args.workers)
