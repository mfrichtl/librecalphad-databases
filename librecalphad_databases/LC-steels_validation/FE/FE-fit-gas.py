"""Evaluate fixed neutral Fe I Cp and review a detached GAS reference state."""

import argparse
from base64 import b64encode
from collections import Counter
import csv
from hashlib import sha256
from html import escape
import json
from pathlib import Path


GAS = Path("datasets/1-unary/Fe/non-equilibrium-thermochemical/GAS")
TRANSITION = Path("datasets/1-unary/Fe/equilibrium-thermochemical")
LEVEL_INVENTORIES = {
    "handbook": (GAS / "LEVELS/FE-LEVEL_WAVENUMBER-GAS-NISTHandbook-FeI.json", 148, "NIST Handbook"),
    "nave": (GAS / "LEVELS/FE-LEVEL_WAVENUMBER-GAS-Nave1994-FeI.json", 846, "Nave et al. (1994)"),
}
SOURCES = {
    "Hultgren": GAS / "CPM/FE-CPM-GAS-Hultgren1973.json",
    **{prop: GAS / prop / f"FE-{prop}-GAS-JANAF-Fe008.json"
       for prop in ("CPM", "SM", "DH", "GM_H298_OVER_T")},
    **{prop: TRANSITION / f"FE-{prop}-LIQUID-GAS-JANAF-Fe003.json"
       for prop in ("GM_VAP", "HM_VAP")},
}
PROPERTIES = ("GM", "HM", "SM", "CPM")
PRESSURE, TREF = 101325., 298.15
BASIS = "Per mole of neutral Fe atoms; G/H in J/mol Fe, S/Cp in J/(mol Fe·K)."
REFERENCE = (
    "Installed Fe LIQUID reference. JANAF 1-bar targets retained at the historical "
    "fixed 101325 Pa evaluation setting without pressure conversion."
)


def cp_model(block, gas_constant):
    """Make the fixed-Cp expression for the normal candidate fitting entry point."""
    values = {"gas_R": [gas_constant, "fix"]}
    z_terms, first_terms, second_terms = ["g_0"], [], []
    values["g_0"] = [block["degeneracy"][0], "fix"]
    for i, (theta, g) in enumerate(zip(block["theta_K"][1:], block["degeneracy"][1:]), 1):
        level, deg = f"theta_{i}", f"g_{i}"
        values[deg], values[level] = [g, "fix"], [theta, "fix"]
        term = f"{deg}*exp(-{level}/T)"
        z_terms.append(term)
        first_terms.append(f"{level}*{term}")
        second_terms.append(f"{level}**2*{term}")
    if len(z_terms) == 1:
        return {"symbolic": {"expression": "5*gas_R/2", "gas_R": values["gas_R"]}}
    z, first, second = ("(" + " + ".join(terms) + ")" for terms in
                        (z_terms, first_terms, second_terms))
    return {"symbolic": {
        "expression": f"gas_R*(5/2 + ({second}/{z} - ({first}/{z})**2)/T**2)",
        **values,
    }}


def partition_properties(t, block, r, h0=0., s0=0.):
    """Independently evaluate G/H/S/Cp from normalized level populations."""
    import numpy as np

    t = np.atleast_1d(np.asarray(t, dtype=float))
    if t.ndim != 1 or not np.all(np.isfinite(t) & (t > 0)):
        raise ValueError("Partition evaluation requires finite, positive temperatures.")
    x = np.asarray(block["theta_K"])[:, None] / t
    weights = np.asarray(block["degeneracy"])[:, None] * np.exp(-x)
    z = weights.sum(axis=0)
    population = weights / z
    mean = (population * x).sum(axis=0)
    variance = (population * (x - mean)**2).sum(axis=0)
    h = h0 + r * t * (2.5 + mean)
    s = s0 + r * (2.5*np.log(t / block["T_ref_K"]) + np.log(z) + mean)
    return np.column_stack((h - t*s, h, s, r * (2.5 + variance)))


def level_block(wave, j, temperature_indices, expected_count):
    import numpy as np
    from scipy.constants import c, h, k

    if (len(wave) != expected_count or len(j) != expected_count
            or np.any(temperature_indices != 0) or not np.all(np.isfinite(wave) & (wave >= 0))
            or any(type(value) is not int or value < 0 for value in j)
            or len(set(zip(wave, j))) != expected_count
            or [value for w, value in zip(wave, j) if w == 0] != [4]):
        raise ValueError("Expected distinct (wavenumber, J) levels and one J=4 ground zero.")

    degeneracy = Counter()
    for wavenumber, angular_momentum in zip(wave, j):
        degeneracy[wavenumber] += 2*angular_momentum + 1
    energies = sorted(degeneracy)
    return {
        "theta_K": [float(w) * (100*h*c/k) for w in energies],
        "degeneracy": [degeneracy[w] for w in energies],
        "T_ref_K": TREF,
    }


def load_inputs(dataset_repo, level_inventory="handbook"):
    import numpy as np
    from espei.datasets import check_dataset

    selections = ("handbook",) if level_inventory == "handbook" else ("handbook", level_inventory)
    sources = {**SOURCES, **{name: LEVEL_INVENTORIES[name][0] for name in selections}}
    records, rows, inventory = {}, {}, {}
    for label, path in sources.items():
        raw = (dataset_repo / path).read_bytes()
        data = json.loads(raw)
        check_dataset(data)
        interphase = label.endswith("_VAP")
        pressure = PRESSURE if label in selections or label == "Hultgren" else 100000.
        expected_output = "LEVEL_WAVENUMBER" if label in selections else (
            "CPM" if label == "Hultgren" else label
        )
        if (data["components"] != ["FE"] or data["output"] != expected_output
                or data.get("disabled", False) is not (label != "Hultgren")
                or data["phases"] != (["LIQUID", "GAS"] if interphase else ["GAS"])
                or data["conditions"]["P"] != pressure):
            raise ValueError(f"Unexpected dataset configuration: {path}")
        if not interphase and data.get("solver") != {
            "mode": "manual", "sublattice_site_ratios": [1], "sublattice_configurations": [["FE"]],
        }:
            raise ValueError(f"Expected a single unit-site Fe GAS endmember: {path}")
        t = np.asarray(data["conditions"]["T"], dtype=float)
        y = np.asarray(data["values"], dtype=float)
        if (t.ndim != 1 or not len(t) or y.shape != (1, len(t), 1)
                or not np.isfinite(t).all() or not np.isfinite(y).all() or np.any(t < 0)):
            raise ValueError(f"Unaligned or invalid source rows: {path}")
        records[label], rows[label] = data, (t, y.ravel())
        inventory[path.as_posix()] = sha256(raw).hexdigest()
    blocks = {}
    for name in selections:
        t, wave = rows[name]
        blocks[name] = level_block(wave, records[name]["J"], t, LEVEL_INVENTORIES[name][1])
    return records, rows, inventory, blocks


def gas_gd():
    from tinydb import where

    return (where("phase_name") == "GAS") & (where("parameter_type") == "GD")


def replace_gas_reference(installed, expression):
    """Transfer the plugin-produced symbol and remove all GAS GD in a copy."""
    import symengine as se
    from pycalphad import variables as v
    from librecalphad_databases.endmember_implementation import _copy_database, _freeze, _metadata

    symbol = se.Symbol("GGASFE")
    records = installed._parameters.all()
    consumers = [row for row in records if symbol in getattr(row["parameter"], "free_symbols", ())]
    if "GGASFE" not in installed.symbols or len(consumers) != 1:
        raise ValueError("Expected one installed GGASFE symbol and one consumer.")
    [consumer] = consumers
    constituents = set(installed.phases["GAS"].constituents[0])
    if (consumer["phase_name"] != "GAS" or consumer["parameter_type"] != "G"
            or consumer["parameter_order"] != 0
            or consumer["constituent_array"] != ((v.Species("FE"),),)
            or installed.phases["GAS"].sublattices != (1.,)
            or not {v.Species("C"), v.Species("FE")} <= constituents <= {
                v.Species("AL"), v.Species("C"), v.Species("FE"),
            }
            or any(symbol in expr.free_symbols for name, expr in installed.symbols.items()
                   if name != "GGASFE")):
        raise ValueError("Unexpected GGASFE consumer or GAS phase layout.")
    gd_query = gas_gd()
    retained = Counter(_freeze(dict(row)) for row in records if not gd_query(row))
    detached = _copy_database(installed)
    detached.symbols["GGASFE"] = expression
    detached._parameters.remove(gd_query)
    if (_metadata(detached) != _metadata(installed)
            or Counter(_freeze(dict(row)) for row in detached._parameters.all()) != retained):
        raise RuntimeError("Out-of-scope changes during detached GAS transfer.")
    return detached


def evaluate(db, phase, components, t, points):
    import numpy as np
    from pycalphad import calculate

    values = np.column_stack([
        calculate(db, components, phase, T=t, P=PRESSURE, N=1, points=points,
                  output=prop)[prop].values.ravel()
        for prop in PROPERTIES
    ])
    if not np.isfinite(values).all():
        raise ValueError(f"Nonfinite {phase} G/H/S/Cp.")
    return values


def check_mixed_gas(db, temperatures, fe, carbon, r):
    import numpy as np
    from pycalphad import Model

    model = Model(db, ["C", "FE"], "GAS")
    maximum = np.zeros(len(PROPERTIES))
    for x_fe in (.01, .25, .5, .75, .99):
        composition = {"FE": x_fe, "C": 1-x_fe}
        points = [[composition[y.species.name] for y in model.site_fractions]]
        actual = evaluate(db, "GAS", ["C", "FE"], temperatures, points)
        expected = x_fe*fe + (1-x_fe)*carbon
        ideal = r * sum(x*np.log(x) for x in composition.values())
        expected[:, 0] += ideal*temperatures
        expected[:, 2] -= ideal
        np.testing.assert_allclose(actual, expected, atol=2e-8, rtol=1e-12)
        maximum = np.maximum(maximum, np.max(abs(actual - expected), axis=0))
    return dict(zip(PROPERTIES, maximum.tolist()))


def cp_equations(block, r, inventory):
    _, count, label = LEVEL_INVENTORIES[inventory]
    return (
        f"R = {r:.15g} J/(mol Fe·K); ideal neutral monatomic Fe, T in K.\n"
        f"Z(T) = Σ_i g_i exp(−θ_i/T), i = 1…{len(block['theta_K'])} "
        f"energy coordinates ({count} neutral Fe I levels, {label}).\n"
        "g_i = 2J_i + 1; θ_i = 100hcṽ_i/k_B in K, with ṽ_i in cm⁻¹.\n"
        "At exactly equal source wavenumbers, g_i is the sum of the levels' weights.\n"
        "The zero-energy level has g = 9; p_i = g_i exp(−θ_i/T)/Z.\n"
        "Cp(T) = 5R/2 + R[Σ_i p_i θ_i² − (Σ_i p_i θ_i)²]/T², in J/(mol Fe·K).\n"
        "One positive-temperature branch. Hultgren evaluation: 298.15–3200 K; "
        "JANAF comparison: 100–6000 K.\n"
        "All level energies, degeneracies and R are fixed. No optimization, synthetic "
        "rows or uncertainty weights.\n"
        "Diagnostic objective: √Σ_i[(Cp(T_i)−Cp_i)/Cp_i]² across the 31 Hultgren "
        "rows, with equal relative-residual weights."
    )


def calibrate(rows, boil, liquid, baseline):
    from libreCalphad.fitting.offsets import fit_thermochemical_offsets

    data = []
    for index, prop in enumerate(("GM", "HM")):
        key = f"{prop}_VAP"
        t, y = rows[key]
        if t.tolist() != [boil]:
            raise ValueError("Expected one shared GAS–LIQUID boiling temperature.")
        data.append({
            "output": prop, "temperature": boil, "observed": float(liquid[index] + y[0]),
            "predicted": float(baseline[index]), "weight": 1.,
            "source": SOURCES[key].as_posix(),
            "reference": "JANAF Fe-003 transition + fixed installed liquid Fe",
        })
    return fit_thermochemical_offsets(
        data, scales={"GM": 1000., "HM": 1000.},
        reference_convention=REFERENCE, normalization_basis=BASIS,
    )


def write_json(path, data):
    with path.open("x", encoding="utf-8") as stream:
        stream.write(json.dumps(data, indent=2, allow_nan=False) + "\n")


def review_report(out, rows, installed, exported, grid, block, r, offsets, metrics, old_eq,
                  inventory, fixed_curves):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    import numpy as np

    h0, s0 = offsets["delta_H"], offsets["delta_S"]
    comparison_keys = ("CPM", "SM", "DH", "GM_H298_OVER_T")
    names = ("Cp [J/(mol Fe·K)]", "S° [J/(mol Fe·K)]", "H − H(298.15 K) [J/mol Fe]",
             "−[G − H(298.15 K)]/T [J/(mol Fe·K)]")

    def comparable(t, props, h_ref):
        g, h, s, cp = props.T
        return cp, s, h - h_ref, -(g - h_ref)/t

    fig = Figure(figsize=(11, 8), layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(2, 2).ravel()
    curves = {"Installed": installed, **fixed_curves, "Detached XML": exported}
    curves = [(label, comparable(grid, props, props[np.searchsorted(grid, TREF), 1]))
              for label, props in curves.items()]
    t_h, y_h = rows["Hultgren"]
    axes[0].scatter(t_h, y_h, s=12, label="Hultgren")
    comparisons = {}
    with (out / "janaf-comparisons.csv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["property", "T_K", "JANAF_Fe008", "installed", *fixed_curves, "candidate_XML"])
        for i, (ax, key, name) in enumerate(zip(axes, comparison_keys, names)):
            for label, series in curves:
                ax.plot(grid, series[i], label=label)
            t, y = rows[key]
            t, y = t[t > 0], y[t > 0]
            ax.scatter(t, y, s=12, label="JANAF Fe-008")
            ax.set(xlabel="T [K]", ylabel=name)
            ax.legend(fontsize="small")
            ax.grid(alpha=.2)
            indices = np.searchsorted(grid, t)
            values = [curve[i][indices] for _, curve in curves]
            writer.writerows(zip([key]*len(t), t, y, *values))
            comparisons[key] = {
                "n": len(t), "RMSE": {label: rmse(values[j] - y)
                                      for j, (label, _) in enumerate(curves)},
                "candidate_minus_JANAF_at_298.15_K": float((values[-1]-y)[t == TREF].item()),
            }
    metrics["JANAF_Fe008_positive_temperature_comparisons"] = comparisons
    plot = out / "gas-properties.png"
    fig.savefig(plot, dpi=150)
    old_g, old_gd = old_eq
    installed_formula = ("G = GGASFE(T) − RT ln[1+exp(−GD(T)/(RT))]."
                         if old_gd else "G = GGASFE(T); no GAS GD.")
    equations = cp_equations(block, r, inventory) + f"""

Candidate baseline and exported reference:
G(T) = H₀ − TS₀ + (5R/2)T[1−ln(T/Tref)] − RT ln Z.
H(T) = H₀ + (5R/2)T + R〈θ〉.
S(T) = S₀ + (5R/2)ln(T/Tref) + R[ln Z + 〈θ〉/T].
Tref = {TREF} K. G, H and H₀ in J/mol Fe; S and S₀ in J/(mol Fe·K).
Zero-offset mathematical baseline: H₀ = S₀ = 0.
Detached XML: H₀ = {h0:.17g}, S₀ = {s0:.17g}.
The comparison uses actual XML export: exp is encoded as a power with a serialized
numeric base and rounded coefficients. XML window: [0,10000) K, only T > 0 modeled.

Offset objective: Σ[(property_baseline + affine_correction − target)/1000 J/mol Fe]²,
unit weights for G and H, rank-two linear solve at the single boiling temperature.
Target G = installed G(LIQUID) + 0; target H = installed H(LIQUID) + ΔvapH.
Only H₀ and S₀ were calibrated; Cp is unaffected. {REFERENCE}

Mixed GAS check: Gm = Σ_i x_i G_i + RTΣ_i x_i ln(x_i), i = C, Fe.
Hm and Cp are mole-fraction averages, Sm = Σ_i x_i S_i − RΣ_i x_i ln(x_i).
Installed comparator: {installed_formula}
G-based properties use S = −dG/dT, H = G + TS, Cp = −T d²G/dT².
Installed GGASFE: {old_g}
"""
    if old_gd:
        equations += f"Installed GD: {old_gd}\n"
    if fixed_curves:
        fixed = metrics["inventory_sensitivity"]
        equations += f"""
Inventory sensitivity (before re-anchoring Nave): the Handbook uses the same equations
with 148 energy coordinates from its own edition. Both fixed-offset curves use the
original Handbook calibration from the same liquid and JANAF anchors:
H₀ = {fixed['shared_H0_J_per_mol_Fe']:.17g}, S₀ = {fixed['shared_S0_J_per_mol_Fe_K']:.17g}.
Neither inventory uses fitted electronic parameters. JANAF agreement is descriptive;
compare S, H − H(298.15 K) and −[G − H(298.15 K)]/T using each curve's own H(298.15 K).
"""
    image = b64encode(plot.read_bytes()).decode("ascii")
    cp_stats = metrics["Hultgren_298.15_to_3200_K_Cp_RMSE"]
    high_cp = metrics["Cp_at_6000_K"]
    (out / "report.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>Neutral Fe GAS review</title>'
        '<style>body{font:16px system-ui;max-width:1040px;margin:2rem auto;padding:0 1rem}'
        'pre{white-space:pre-wrap;overflow-wrap:anywhere}img{max-width:100%}</style>'
        '<h1>Neutral atomic Fe GAS — detached review</h1>'
        '<p>Unapproved candidate. Hultgren and JANAF are evaluated references with potentially '
        'shared evidence. The finite Fe I list is incomplete at high temperature; '
        'the model covers neutral atoms only. Printed JANAF T=0 rows are archival.</p>'
        f'<p>The fixed level sum gives a Cp RMSE of {cp_stats["candidate"]:.4f} versus '
        f'{cp_stats["installed"]:.4f} J/(mol Fe·K) for the installed model over '
        '298.15–3200 K (Hultgren). At 6000 K it gives '
        f'{high_cp["candidate"]:.3f} versus {high_cp["JANAF"]:.3f} J/(mol Fe·K) in JANAF.</p>'
        f'<h2>Equations and reference convention</h2><pre>{escape(equations)}</pre>'
        f'<h2>Results</h2><pre>{escape(json.dumps(metrics, indent=2))}</pre>'
        f'<img alt="Fe GAS properties compared with evaluated tables" src="data:image/png;base64,{image}">'
        '<p>The boiling temperature and latent heat are calibration checks. The C/Fe GAS '
        'mixture check verifies the endmember and ideal-mixing implementation; it does '
        'not validate real alloy vapor.</p></html>\n',
        encoding="utf-8",
    )


def rmse(values):
    import numpy as np

    return float(np.sqrt(np.mean(values**2)))


def compare_inventories(out, rows, grid, blocks, r, boil, liquid):
    import numpy as np

    fixed = calibrate(rows, boil, liquid, partition_properties([boil], blocks["handbook"], r)[0])
    h0, s0 = fixed["delta_H"], fixed["delta_S"]
    curves = {
        label: partition_properties(grid, blocks[key], r, h0, s0)
        for key, label in (("handbook", "Handbook, fixed offsets"), ("nave", "Nave, fixed offsets"))
    }
    with (out / "inventory-comparison.csv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["T_K", *(f"{label}: {p}" for label in curves for p in PROPERTIES)])
        writer.writerows(zip(grid, *[column for curve in curves.values() for column in curve.T]))

    t_h, y_h = rows["Hultgren"]
    t_j, y_j = rows["CPM"]
    high = t_j > t_h.max()
    rmse_h, rmse_j, at_6000 = {}, {}, {}
    for label, curve in curves.items():
        rmse_h[label] = rmse(curve[np.searchsorted(grid, t_h), 3] - y_h)
        rmse_j[label] = rmse(curve[np.searchsorted(grid, t_j[high]), 3] - y_j[high])
        at_6000[label] = float(curve[np.searchsorted(grid, 6000.), 3])
    at_6000["JANAF"] = float(y_j[t_j == 6000.].item())
    return curves, {
        "shared_H0_J_per_mol_Fe": h0,
        "shared_S0_J_per_mol_Fe_K": s0,
        "Hultgren_298.15_to_3200_K_Cp_RMSE": rmse_h,
        "JANAF_above_3200_K_Cp_RMSE": rmse_j,
        "Cp_at_6000_K": at_6000,
    }


def run(args):
    import numpy as np
    import pycalphad
    from pycalphad import Database, variables as v
    from scipy.optimize import brentq
    from libreCalphad.fitting import fit_heat_capacity_candidate, save_candidate
    from librecalphad_databases.db_utils import write_database_xml
    from librecalphad_databases.endmember_implementation import verify_implementation_roundtrip
    from librecalphad_databases.unary_trial import _stage

    out = args.output_dir
    inventory = args.level_inventory
    records, rows, hashes, blocks = load_inputs(args.datasets, inventory)
    block = blocks[inventory]
    sources = {name: (args.refstates / name).read_bytes()
               for name in ("LCRefstates.json", "LCSERparams.json", "refstate.py")}
    sources.update({"installed.xml": args.database.read_bytes(),
                    "unary-seed-source.xml": args.unary_seed.read_bytes()})
    out.mkdir()
    marker = out / ".incomplete"
    marker.write_text("Incomplete detached review. Do not use the outputs.\n")
    inputs = out / "inputs"
    inputs.mkdir()
    for name, raw in sources.items():
        (inputs / name).write_bytes(raw)
    for path, expected in hashes.items():
        raw = (args.datasets / path).read_bytes()
        if sha256(raw).hexdigest() != expected:
            raise RuntimeError(f"Dataset changed during staging: {path}")
        dest = inputs / path
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(raw)
    (out / "run.py").write_bytes(Path(__file__).read_bytes())
    r = float(v.R)
    equations = cp_equations(block, r, inventory)
    cp = fit_heat_capacity_candidate(
        [records["Hultgren"]], cp_model(block, r), normalization_basis=BASIS,
        provenance={"datasets_sha256": hashes, "selected": SOURCES["Hultgren"].as_posix(),
                    "levels": LEVEL_INVENTORIES[inventory][0].as_posix(), "model_equations": equations,
                    "driver_sha256": sha256((out / "run.py").read_bytes()).hexdigest()},
    )
    save_candidate(cp, out / "candidate", model_equations=equations)
    if not cp.numerically_valid or cp.outcome != "not_optimized":
        raise RuntimeError("Expected a numerically valid all-fixed Cp candidate.")
    t_h, y_h = rows["Hultgren"]
    np.testing.assert_array_equal(cp.provenance["evaluation"]["temperature"], t_h)
    np.testing.assert_array_equal(cp.provenance["evaluation"]["observed_Cp"], y_h)
    np.testing.assert_allclose(cp.predictions, partition_properties(t_h, block, r)[:, 3],
                               atol=1e-10, rtol=0)

    installed = Database(inputs / "installed.xml")
    boil = float(rows["GM_VAP"][0].item())
    liquid = evaluate(installed, "LIQUID", ["FE"], [boil], [[1.]])[0]
    j_t, j_cp = rows["CPM"]
    grid = np.unique(np.r_[np.linspace(100., 6000., 601), t_h, j_t[j_t > 0], boil])
    fixed_curves, sensitivity = {}, None
    if inventory == "nave":
        fixed_curves, sensitivity = compare_inventories(out, rows, grid, blocks, r, boil, liquid)
    baseline = partition_properties([boil], block, r)[0]
    offsets = calibrate(rows, boil, liquid, baseline)
    write_json(out / "offsets.json", offsets)
    h0, s0 = offsets["delta_H"], offsets["delta_S"]
    model = {"monatomic_partition": block, "offset": {"HM": [h0], "SM": [s0]}}

    # Use an isolated unary seed to generate the alias through the existing
    # plugin, then transfer only the symbol into the detached full database.
    unary = Database(inputs / "unary-seed-source.xml")
    unary.add_phase("GAS", {}, [1.])
    unary.add_phase_constituents("GAS", [["FE"]])
    unary.to_file(inputs / "seed.xml", fmt="xml")
    write_json(out / "observations.json", [])
    (out / "title.txt").write_text("Neutral Fe GAS Gibbs reference\n")
    probe = [100., TREF, 1000., boil, 6000.]
    spec = {
        "reference_role": "nonstable", "baseline_only": True, "element": "FE", "phase": "GAS",
        "configuration": ["FE"], "components": ["FE", "VA"], "site_ratios": [1.],
        "stable_phase": "BCC_A2", "stable_symbol": "GHSERFE", "phase_symbol": "GGASFE",
        "registry_key": "FE-GAS", "grid": probe, "pressure": PRESSURE,
        "xml_relative_tolerance": 1e-8, "normalization_basis": BASIS,
        "reference_convention": REFERENCE, "review_reason": "Detached Fe I partition-sum review.",
    }
    registry = json.loads(sources["LCRefstates.json"])
    stage = out / "generated"
    worker = _stage(stage, model, registry, sources["LCSERparams.json"], sources["refstate.py"], spec)
    if json.loads((stage / "plugin/LCRefstates.json").read_bytes()) != {**registry, "FE-GAS": model}:
        raise RuntimeError("The staged registry changed outside FE-GAS.")
    generated = Database(stage / "database.xml")
    detached = replace_gas_reference(installed, generated.symbols["GGASFE"])
    path = out / "LC-steels-thermo.xml"
    write_database_xml(detached, path)
    reloaded = Database(path)
    structural = verify_implementation_roundtrip(detached, reloaded)
    if reloaded.search(gas_gd()):
        raise RuntimeError("Unexpected GAS GD after XML round-trip.")

    expected = partition_properties(grid, block, r, h0, s0)
    old, memory, exported = (evaluate(db, "GAS", ["FE"], grid, [[1.]])
                             for db in (installed, detached, reloaded))
    for actual in (memory, exported):
        np.testing.assert_allclose(actual, expected, atol=2e-8, rtol=1e-12)
    carbon_before, carbon = (evaluate(db, "GAS", ["C"], grid, [[1.]])
                             for db in (installed, reloaded))
    np.testing.assert_allclose(carbon, carbon_before, atol=2e-8, rtol=1e-12)
    mixed = check_mixed_gas(reloaded, grid, exported, carbon, r)
    condensed = {}
    for phase in ("BCC_A2", "FCC_A1", "LIQUID"):
        points = [[1.] * len(installed.phases[phase].sublattices)]
        before, after = (evaluate(db, phase, ["FE", "VA"], grid, points)
                         for db in (installed, reloaded))
        np.testing.assert_allclose(after, before, atol=2e-8, rtol=1e-12)
        condensed[phase] = dict(zip(PROPERTIES, np.max(abs(after-before), axis=0).tolist()))

    def gap(temperature):
        gas = evaluate(reloaded, "GAS", ["FE"], [temperature], [[1.]])[0]
        liq = evaluate(reloaded, "LIQUID", ["FE"], [temperature], [[1.]])[0]
        return gas - liq

    crossing = brentq(lambda t: gap(t)[0], boil-50, boil+50, xtol=1e-8)
    delta = gap(crossing)
    np.testing.assert_allclose([crossing, delta[0], delta[1]],
                               [boil, 0., rows["HM_VAP"][1].item()], atol=2e-6, rtol=0)
    phases = reloaded.phases
    order = ("BCC_A2", "FCC_A1", "LIQUID", "GAS")
    sides = [boil-1, boil+1]
    stability = [evaluate(reloaded, phase, ["FE", "VA"], sides,
                          [[1.] * len(phases[phase].sublattices)])[:, 0] for phase in order]
    winners = [order[i] for i in np.argmin(stability, axis=0)]
    if winners != ["LIQUID", "GAS"]:
        raise RuntimeError(f"Unexpected stable phases across boiling: {winners}.")

    at_h = old[np.searchsorted(grid, t_h), 3]
    high = j_t > t_h.max()
    at_j = np.searchsorted(grid, j_t[high])
    metrics = {
        "level_inventory": inventory, "source_levels": LEVEL_INVENTORIES[inventory][1],
        "partition_energy_coordinates": len(block["theta_K"]),
        "Cp_status": cp.outcome, "Cp_diagnostic_objective": cp.objective_value,
        "Hultgren_298.15_to_3200_K_Cp_RMSE": {
            "candidate": rmse(np.asarray(cp.predictions)-y_h), "installed": rmse(at_h-y_h),
        },
        "JANAF_above_3200_K_Cp_RMSE": {
            "candidate": rmse(exported[at_j, 3]-j_cp[high]),
            "installed": rmse(old[at_j, 3]-j_cp[high]),
        },
        "Cp_at_6000_K": {"candidate": exported[-1, 3], "installed": old[-1, 3], "JANAF": j_cp[-1]},
        "boiling_K": crossing, "vaporization_J_per_mol_Fe": delta[1],
        "stable_phases_at_Tboil_minus_plus_1_K": winners,
        "XML_check": structural["status"], "GAS_GD_removed": len(installed.search(gas_gd())),
        "XML_bytes": path.stat().st_size,
        "property_grid_count": len(grid),
        "max_abs_XML_vs_partition": dict(zip(PROPERTIES, np.max(abs(exported-expected), axis=0).tolist())),
        "max_abs_C_GAS_change": dict(zip(PROPERTIES, np.max(abs(carbon-carbon_before), axis=0).tolist())),
        "max_abs_condensed_Fe_change": condensed,
        "max_abs_mixed_GAS_vs_ideal": mixed,
        "plugin_XML_check": worker["generation"]["stored_XML_preservation"]["status"],
    }
    if sensitivity is not None:
        metrics["inventory_sensitivity"] = sensitivity
    review_report(out, rows, old, exported, grid, block, r, offsets, metrics,
                  (str(installed.symbols["GGASFE"]),
                   "; ".join(str(record["parameter"]) for record in installed.search(gas_gd()))),
                  inventory, fixed_curves)
    write_json(out / "metrics.json", metrics)
    hashes_out = {p.relative_to(out).as_posix(): sha256(p.read_bytes()).hexdigest()
                  for p in sorted(out.rglob("*")) if p.is_file() and p != marker}
    write_json(out / "manifest.json", {
        "completion_status": "complete", "assessment_status": "unapproved",
        "pycalphad_version": pycalphad.__version__, "files": hashes_out,
    })
    marker.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("datasets", "database", "unary-seed", "refstates", "output-dir"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--level-inventory", choices=tuple(LEVEL_INVENTORIES), default="handbook",
                        help="Neutral Fe I inventory for the detached candidate (default: handbook).")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
