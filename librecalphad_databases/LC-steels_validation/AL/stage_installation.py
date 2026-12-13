"""Stage and verify the selected aluminum assessment without editing live files."""

import argparse
from collections import Counter
from copy import deepcopy
from functools import partial
from importlib.metadata import version
import json
import os
from pathlib import Path
from shutil import copyfile
import subprocess
import sys

from lxml import etree as ET
import numpy as np
from numpy.polynomial import Chebyshev, Polynomial
from pycalphad import Database, Model, calculate
from pycalphad_xml.parser import convert_symbolic_to_nodes, this_dir
from scipy.constants import h, k
from scipy.optimize import brentq

from bigdeli_baseline import evaluate_bigdeli_fcc
from fcc_dilation import acoustic_and_einstein
from fit_fcc_dilation import digest, write_json
from fit_joint_energy import (
    BIGDELI, DH, FUSION, HIGH, LEITNER, LOW, MCDONALD, P_REF, PUBLISHED, R, SCHMIDT_CP, T_REF,
    data, inputs_and_models, metrics, ordinates, reference_check, score_fcc_and_gas, shifted,
    verify_manifest, write_csv,
)
from librecalphad_databases.db_utils import upsert_db_param_from_models
from librecalphad_databases.validation import check_integrity


PHASES = {"FCC_A1": ["AL", "VA"], "LIQUID": ["AL"], "GAS": ["AL"]}
PROPERTIES = ("GM", "HM", "SM", "CPM")
END = 10000.
ENERGY_HASH = "6b83698f188e3773de7646ada5801442a579d9557cac0139722a652647d7e1a4"
PRIOR_HASH = "3b43799b270df243eee1f6e33c34f88eaeec8f25df285de90accc4494e40602a"
TOLERANCES = np.array([1e-6, 1e-6, 2e-9, 5e-7])


def checked_parent(parent, fcc_parent, cp_parent):
    manifest, hashes = verify_manifest(parent)
    if digest(manifest) != ENERGY_HASH:
        raise ValueError("Expected the reviewed al-joint-energy-001, without the quartic.")
    for name, directory in (("fcc", fcc_parent), ("cp", cp_parent)):
        manifest, _ = verify_manifest(directory)
        if digest(manifest) != hashes[f"parents/{name}/manifest.json"]:
            raise ValueError(f"Unexpected {name} Cp parent")
    for script in ("fit_joint_energy.py", "fit_fcc_dilation.py", "fcc_dilation.py",
                   "fcc_volume.py", "bigdeli_baseline.py"):
        if digest(Path(__file__).with_name(script).read_bytes()) != hashes[script]:
            raise ValueError(f"Evaluator differs from the reviewed parent: {script}")
    records = {path.relative_to("inputs"): json.loads((parent / path).read_bytes())
               for name in hashes if (path := Path(name)).parts[0] == "inputs"}
    return records


def fcc_intervals(fcc, terms):
    """Interpolate Cp/T locally, then integrate each branch twice into G."""
    cp, knots = (fcc.keywords[name] for name in ("cp", "knots"))
    edges = np.unique(np.r_[LOW, knots[(LOW < knots) & (knots < HIGH)], HIGH])
    # Keep source knots, and subdivide the longer interpolation intervals.
    edges = np.r_[np.concatenate([np.linspace(a, b, int(np.ceil((b-a)/12))+1)[:-1]
                                  for a, b in zip(edges[:-1], edges[1:], strict=True)]), HIGH]
    _, enthalpy, entropy, capacity = fcc(edges)
    theta_a, theta_e, w, gamma = (terms[key] for key in ("theta_A", "theta_E", "w", "gamma_e"))
    radius = f"sqrt({theta_a**2!r}+T**2)"
    # Analytic Cv Gibbs energy with thermal (zero at 0 K) H/S primitives.
    cv_g = (f"{3*R*w!r}*(2*({radius}-{theta_a!r})-T*ln((T+{radius})/{theta_a!r}))"
            f"+{3*R*(1-w)!r}*T*ln(1-exp(-{theta_e!r}/T))-{gamma/2!r}*T**2")
    cv, cv_h = acoustic_and_einstein(LOW, terms, R)
    x = theta_e/LOW
    cv_s = (3*R*w*(np.arcsinh(LOW/theta_a)-LOW/np.hypot(LOW, theta_a))
            + 3*R*(1-w)*(x/np.expm1(x)-np.log1p(-np.exp(-x))) + gamma*LOW)
    # Alpha ~ T^3, so the dilation increment scales as T^7 near zero.
    delta = capacity[0]-cv
    h0 = float(enthalpy[0]-cv_h-delta*LOW/8)
    s0 = float(entropy[0]-cv_s-delta/7)
    branches = [dict(lower=0., upper=LOW, expression=(
        f"{h0!r}-({s0!r})*T+{cv_g}-{float(delta*LOW/56)!r}*(T/{LOW!r})**8"
    ))]
    nodes = (1-np.cos(np.linspace(0., np.pi, 9)))/2
    for a, b, h_a, s_a in zip(edges[:-1], edges[1:], enthalpy[:-1], entropy[:-1], strict=True):
        width = float(b-a)
        a = float(a)
        t = a + width*nodes
        p = Chebyshev.fit(nodes, cp(t)/t, 8, domain=[0, 1]).convert(kind=Polynomial)
        # Rebase the primitive at x=0: no constant or linear component.
        primitive = -width**2 * p.integ(2)
        x = f"((T-{a!r})/{width!r})"
        correction = "+".join(f"({float(coef)!r})*{x}**{i}"
                              for i, coef in enumerate(primitive.coef[2:], start=2))
        branches.append(dict(lower=a, upper=float(b), expression=(
            f"{float(h_a)!r}-({float(s_a)!r})*T+{correction}"
        )))
    h, s, c = map(float, (enthalpy[-1], entropy[-1], capacity[-1]))
    branches.append(dict(lower=HIGH, upper=END, expression=(
        f"{h!r}-({s!r})*T+{c!r}*(T-{HIGH!r}-T*ln(T/{HIGH!r}))"
    )))
    return branches, -h0


def add_registry_entries(source, target, entries):
    raw = source.read_text()
    old = json.loads(raw)
    for key in old.keys() & entries.keys():
        if old[key] != entries[key]:
            raise ValueError(f"Existing registry entry differs: {key}")
    additions = {key: value for key, value in entries.items() if key not in old}
    if additions:
        # Preserve the formatting and literals of the installed Fe/C inputs.
        raw = raw.rstrip().removesuffix("}").rstrip()
        raw += (",\n" if old else "\n") + json.dumps(additions, indent=1, allow_nan=False)[2:] + "\n"
    target.write_text(raw)


def prepare_registry(out, refstates, fcc, coefficients, liquid, gas):
    plugin = out / "plugin"
    plugin.mkdir()
    for name in ("refstate.py", "LCRefstates.json", "LCSERparams.json"):
        copyfile(refstates / name, out / f"prior-{name}")
    copyfile(out / "prior-refstate.py", plugin / "refstate.py")
    branches, h298 = fcc_intervals(fcc, coefficients["FCC_shape"])
    shape = liquid.keywords["shape"].keywords
    offset = {"HM": [liquid.keywords["offset_h"]], "SM": [liquid.keywords["offset_s"]]}
    # Rewrite the detached translational normalization in the builder's T_ref convention.
    partition = gas.keywords["shape"].keywords
    entropy = R*(1.5*np.log(2*np.pi*partition["mass"]*k/h**2) + np.log(k/P_REF)
                 + 2.5*(1+np.log(T_REF)))
    # Equal tabulated energies have a single Boltzmann factor with summed
    # degeneracy. This retains all 114 states in a strictly increasing list.
    levels, inverse = np.unique(partition["levels"], return_inverse=True)
    degeneracy = np.bincount(inverse, weights=partition["degeneracy"])
    entries = {
        "AL": {"gibbs_intervals": branches},
        "AL-FCC_A1": "GHSERAL",
        "AL-LIQUID": {"symbolic": {"expression": "gamma_e*T", "gamma_e": [shape["gamma"]],
                                   "temp_bounds": [0, END]}, "offset": offset},
        "AL-GAS": {"monatomic_partition": {"theta_K": levels.tolist(),
                                           "degeneracy": degeneracy.astype(int).tolist(), "T_ref_K": T_REF},
                   "offset": {"HM": [gas.keywords["offset_h"]], "SM": [float(entropy)]}},
    }
    ser = {"AL": {"phase": "FCC_A1", "mass": coefficients["gas_mass_Da"],
                  "H298": h298, "S298": coefficients["FCC_S298_J_mol_K"]}}
    for name, additions in (("LCRefstates.json", entries), ("LCSERparams.json", ser)):
        add_registry_entries(out / f"prior-{name}", plugin / name, additions)
    native = {
        "einstein": {"theta": [shape["theta"]]},
        "two-state": {"expression": "A-B*T+C*T*log(T)",
                      "A": [shape["a"]], "B": [shape["b"]], "C": [shape["c_term"]]},
    }
    write_json(out / "native-liquid.json", native)
    return np.array([branch["lower"] for branch in branches[1:]])


def evaluated(db, phase, t, points=None, components=None, pressure=P_REF):
    if components is None:
        components = ["AL", "VA"] if phase != "GAS" else ["AL"]
    if points is None:
        if phase != "FCC_A1" or len(db.phases[phase].constituents[0]) == 1:
            points = [[1., 1.]] if phase == "FCC_A1" else [[1.]]
        else:
            points = [[1., 0., 1.]]
    # At a fixed endmember each output reduces to a one-dimensional T grid.
    return np.asarray([calculate(db, components, phase, T=t, P=pressure, points=points,
                                 output=prop)[prop].values.ravel() for prop in PROPERTIES])


def generate(out):
    """Fresh-process generation with the staged LCRefState entry point."""
    from importlib import metadata

    plugin = out / "plugin"
    sys.path.insert(0, str(plugin))
    discover = metadata.entry_points

    def entry_points(*args, **kwargs):
        if not args and kwargs.get("group") == "espei.reference_states":
            return metadata.EntryPoints([metadata.EntryPoint("LCRefState", "refstate", "espei.reference_states")])
        return discover(*args, **kwargs)

    metadata.entry_points = entry_points
    try:
        import espei
    finally:
        metadata.entry_points = discover
    from espei.utils import PickleableTinyDB
    import refstate
    from symengine import Symbol
    from tinydb.storages import MemoryStorage

    if (Path(refstate.__file__) != plugin / "refstate.py"
            or espei.refdata.LCRefStateStable is not refstate.LCRefStateStable):
        raise ValueError("ESPEI did not bind the staged aluminum reference states")
    phase_models = {
        "components": ["AL", "VA"],
        "phases": {phase: {"sublattice_model": [[sp] for sp in names],
                           "sublattice_site_ratios": [1]*len(names)} for phase, names in PHASES.items()},
    }
    datasets = PickleableTinyDB(storage=MemoryStorage)
    try:
        db = espei.generate_parameters(phase_models, datasets, "LCRefState", "linear")
    finally:
        datasets.close()
    al, = (sp for sp in db.species if sp.name == "AL")
    native = json.loads((out / "native-liquid.json").read_bytes())
    upsert_db_param_from_models(db, native, "LIQUID", ((al,),))
    if (Counter(row["parameter_type"] for row in db._parameters.all()) != {"G": 3, "THETA": 1, "GD": 1}
            or db.symbols["GHSERAL"] != refstate.LCRefStateStable["AL"]):
        raise ValueError("Unexpected CEF unary records")
    for phase in PHASES:
        record, = (row for row in db._parameters.all()
                   if row["phase_name"] == phase and row["parameter_type"] == "G")
        symbol = "G" + phase[:3] + "AL"
        if record["parameter"] != Symbol(symbol) or db.symbols[symbol] != refstate.LCRefState["AL", phase]:
            raise ValueError(f"Unexpected LCRefState unary energy in {phase}")
    # Convert the evaluated occupied CEF expression into a SUBG pure-pair
    # expression. Model removes the single-interval masks from this unary.
    liquid_model = Model(db, ["AL"], "LIQUID")
    expression = liquid_model.GM.subs({y: 1 for y in liquid_model.site_fractions})
    nodes = convert_symbolic_to_nodes(expression)
    if len(nodes) != 1 or not isinstance(nodes[0], str):
        raise ValueError("Expected one explicit pure liquid expression")
    (out / "subg-expression.txt").write_text(nodes[0] + "\n")
    grid = json.loads((out / "probes.json").read_bytes())
    write_json(out / "native.json", {phase: evaluated(db, phase, ts).tolist() for phase, ts in grid.items()})
    db.to_file(out / "al-cef.xml", fmt="xml")


def append(parent, node, depth):
    if len(parent):
        parent[-1].tail = "\n" + "  "*depth
    parent.append(node)
    node.tail = "\n" + "  "*(depth-1)


def parameter(phase, kind, sites, expression=None):
    record = ET.Element("Parameter", type=kind)
    if expression is not None:
        record.text = expression
    if kind == "G":
        ET.SubElement(record, "Order").text = "0"
    array = ET.SubElement(record, "ConstituentArray")
    for index, names in enumerate(sites):
        site = ET.SubElement(array, "Site", refid=str(index))
        for name in names:
            ET.SubElement(site, "Constituent", refid=name)
    ET.indent(record, level=2)
    append(phase, record, 2)
    return record


def full_export(out, prior):
    xml = ET.parse(prior)
    root, cef = xml.getroot(), ET.parse(out / "al-cef.xml").getroot()
    element = deepcopy(cef.find("ChemicalElement[@id='AL']"))
    # Keep the pre-existing XML nodes and numeric spellings byte-for-byte.
    root.insert(root.index(root.find("ChemicalElement")), element)
    element.tail = "\n  "
    for name in ("GHSERAL", "GFCCAL", "GGASAL"):
        append(root, deepcopy(cef.find(f"Expr[@id='{name}']")), 1)
    liq = ET.Element("Expr", id="GALSUBG")
    liq.text = (out / "subg-expression.txt").read_text().strip()
    append(root, liq, 1)
    for name in PHASES:
        phase = root.find(f"Phase[@id='{name}']")
        first, *others = phase.findall("Model/ConstituentArray/Site")
        append(first, ET.Element("Constituent", refid="AL"), 5)
        if name != "LIQUID":
            append(phase, deepcopy(cef.find(f"Phase[@id='{name}']/Parameter[@type='G']")), 2)
        if name == "FCC_A1":
            second, = others
            if set(second.xpath("Constituent/@refid")) != {"C", "VA"}:
                raise ValueError("Unexpected FCC interstitial sites")
            parameter(phase, "G", (("AL",), ("C",)),
                      f"{first.get('ratio')}*GHSERAL+{second.get('ratio')}*GHSERCC")
        if name == "LIQUID":
            cations = phase.find("Model/ChemicalGroups/Cations")
            group = str(1 + max(int(n) for n in cations.xpath("Constituent/@groupid")))
            append(cations, ET.Element("Constituent", refid="AL", groupid=group), 5)
            pair = parameter(phase, "MQMG", (("AL",), ("VA",)), "GALSUBG")
            ET.SubElement(pair, "Zeta").text = "1"
            ET.SubElement(pair, "StoichiometricFactors").text = "1 0 1 0 0"
            # Match the pure Fe/C coordination. Explicit neutral cross-pair
            # coordinations avoid the charged-ion fallback's zero denominator.
            for other in ("AL", "C", "FE"):
                pair = parameter(phase, "MQMZ", (("AL", other), ("VA", "VA")))
                ET.SubElement(pair, "Coordinations").text = "6.0 6.0 6.0 6.0"
            for node in phase.findall("Parameter")[-4:]:
                ET.indent(node, level=2)
    ET.RelaxNG(ET.parse(this_dir / "database.rng")).assertValid(xml)
    contents = ET.tostring(xml, encoding="utf-8", xml_declaration=False)
    (out / "LC-steels-thermo.xml").write_bytes(
        b'<?xml version="1.0"?>\n' + contents.replace(b"?><Database", b"?>\n<Database", 1) + b"\n"
    )


def check_fe_c(prior, installed):
    assert all(prior.symbols[name] == installed.symbols[name] for name in prior.symbols)
    assert all(prior.refstates[name] == installed.refstates[name] for name in prior.refstates)
    unselected = [row for row in installed._parameters
                  if all(sp.name != "AL" for site in row["constituent_array"] for sp in site)]
    assert unselected == list(prior._parameters)
    for phase in prior.phases:
        components = ["FE", "C", "VA"]
        old, new = (Model(db, components, phase) for db in (prior, installed))
        assert old.site_fractions == new.site_fractions, phase
        assert old.ast == new.ast, phase


def compare_bigdeli(out, live, parent, records, rows, melt):
    comparison, matched, evidence = [], [], {}
    t_obs, cp_obs, sources = zip(*rows, strict=True)
    t_obs, cp_obs = np.asarray(t_obs), np.asarray(cp_obs)
    for name, path in BIGDELI.items():
        source = parent / "inputs" / path
        knot = records[path]["source"]["breakpoint_K"]
        ts = np.unique(np.r_[np.linspace(LOW, HIGH, 501), t_obs, np.nextafter(T_REF, 0), T_REF, HIGH,
                             np.linspace(melt, records[path]["source"]["upper_bound_K"]-1, 401),
                             np.nextafter(knot, 0), knot, np.nextafter(knot, np.inf)])
        bench = evaluate_bigdeli_fcc(source, ts)
        branch_check = np.searchsorted(ts, [np.nextafter(knot, 0), knot, np.nextafter(knot, np.inf)])
        assert bench["branch"][branch_check].tolist() == ["lower", "upper", "upper"]
        keys = list(bench)[3:]
        raw = np.asarray([bench[key] for key in keys])
        aligned = raw.copy()
        aligned[:2] -= raw[1, np.searchsorted(ts, T_REF)]
        reviewed = ts <= melt
        fcc_xml = np.full_like(raw, np.nan)
        fcc_xml[:, reviewed] = evaluated(live, "FCC_A1", ts[reviewed], pressure=P_REF)
        comparison.extend((name, *row) for row in zip(
            ts, bench["branch"], bench["analytic_extension"], reviewed, *raw, *aligned,
            *fcc_xml, *(fcc_xml-aligned), strict=True,
        ))
        idx = np.searchsorted(ts, t_obs)
        bulk, benchmark = fcc_xml[3, idx], aligned[3, idx]
        matched.extend((name, label, "CPM", t, "", original, a, b)
                       for label, t, original, a, b in zip(sources, t_obs, cp_obs, bulk, benchmark, strict=True))
        result = {"pressure_Pa": P_REF, "source": path.as_posix(), "source_jump_at_K": knot,
                  "upper_minus_lower": dict(zip(PROPERTIES, np.diff(raw[:, branch_check[:2]], axis=1).ravel(),
                                                 strict=True)),
                  "Cp_933.25_K": float(aligned[3, np.searchsorted(ts, HIGH)])}
        for label, mask in (("all Cp observations", np.ones(len(t_obs), dtype=bool)), ("Cp below 60 K", t_obs < 60)):
            result[label] = {key: metrics(cp_obs[mask], values[mask])
                             for key, values in (("Al XML", bulk), ("Bigdeli", benchmark))}
        for label, (record, reference, _) in DH.items():
            t, obs = ordinates(records[record], "DH")
            pair = np.r_[reference, t]
            bulk = evaluated(live, "FCC_A1", pair)[1]
            base = evaluate_bigdeli_fcc(source, pair)[keys[1]]
            bulk, base = bulk[1:] - bulk[0], base[1:] - base[0]
            result[label] = {"Al XML": metrics(obs, bulk), "Bigdeli": metrics(obs, base)}
            matched.extend((name, label, "DH", tx, reference, measured, a, b)
                           for tx, measured, a, b in zip(t, obs, bulk, base, strict=True))
        evidence[name] = result
    write_csv(out / "bigdeli-1bar.csv", ("benchmark", "T_K", "branch", "analytic_extension_below_298.15_K",
              "Al_in_reviewed_range", *(f"{label} {prop}" for label in ("Bigdeli raw", "Bigdeli aligned",
                                          "Al XML", "Al minus Bigdeli") for prop in PROPERTIES)),
              (tuple("" if isinstance(value, float) and np.isnan(value) else value for value in row)
               for row in comparison))
    write_csv(out / "bigdeli-matched-observations.csv", ("benchmark", "source", "observable", "T_K",
              "T_reference_K", "observed_at_reported_pressure_SI", "Al_XML_1bar_SI", "Bigdeli_1bar_SI"), matched)
    return evidence


def compare_liquid(out, live, records):
    h_ref = evaluated(live, "FCC_A1", [T_REF])[1, 0]
    evidence, rows = {}, []
    for path, pressure, observable in ((MCDONALD, 101325, "DH"), (LEITNER, 230000, "DH"),
                                       (SCHMIDT_CP, 101325, "CPM")):
        t, observed = data(records, path, observable, ["LIQUID"], pressure)
        values = evaluated(live, "LIQUID", t, pressure=pressure)
        if observable == "DH":
            reference_check(records[path], "FCC_A1", T_REF)
            predicted, reference = values[1]-h_ref, T_REF
        else:
            predicted, reference = values[3], ""
        source = path.as_posix()
        evidence[source] = metrics(observed, predicted)
        rows.extend((source, observable, tx, pressure, reference, y, calc, calc-y)
                    for tx, y, calc in zip(t, observed, predicted, strict=True))
    write_csv(out / "liquid-observations.csv", ("source", "observable", "T_K", "P_reported_Pa",
              "FCC_T_reference_K", "observed_SI", "predicted_SI", "residual_SI"), rows)
    return evidence


def check_properties(out, prior, parent, records, fcc, liquid, gas, melt, probes, rows):
    cef = Database(out / "al-cef.xml")
    live = Database(out / "LC-steels-thermo.xml")
    check_fe_c(Database(prior), live)
    native = json.loads((out / "native.json").read_bytes())
    errors = {}
    for phase, ts in probes.items():
        grid = np.array(ts)
        if phase == "FCC_A1":
            reviewed = (grid >= LOW) & (grid <= melt)
            expected = np.asarray(fcc(grid[reviewed]))
        else:
            reviewed = slice(None)
            expected = np.asarray((liquid if phase == "LIQUID" else gas)(grid))
        predictions = {"CEF before XML": np.asarray(native[phase]),
                       "CEF reloaded": evaluated(cef, phase, ts),
                       "LC-steels reloaded": evaluated(live, phase, ts)}
        errors[phase] = {}
        for label, values in predictions.items():
            assert np.all(np.isfinite(values)), (phase, label)
            error = np.max(abs(values[:, reviewed]-expected), axis=1)
            if np.any(error > TOLERANCES):
                raise ValueError(f"{phase}, {label}: {dict(zip(PROPERTIES, error))}")
            np.testing.assert_allclose(values, predictions["CEF before XML"], atol=1e-7, rtol=1e-12)
            errors[phase][label] = dict(zip(PROPERTIES, error.tolist(), strict=True))
        write_csv(out / f"{phase}-parity.csv", ("T_K", "parent_in_review", *(
            f"{label} {prop}" for label in predictions for prop in PROPERTIES
        )), zip(grid, np.isin(grid, grid[reviewed]), *(x for v in predictions.values() for x in v), strict=True))

    # The formula-unit ``AL:C`` energy becomes an equal-weight mean per mole atoms.
    ts = [7.152, T_REF, 900., HIGH]
    add = evaluated(live, "FCC_A1", ts, [[1, 0, 1, 0]], ["AL", "C", "VA"])
    pure = evaluated(live, "FCC_A1", ts)
    graphite = evaluated(live, "GRAPHITE_A9", ts, [[1]], ["C"])
    np.testing.assert_allclose(add, (pure+graphite)/2, atol=1e-8, rtol=0)
    # Instantiate the Al-containing liquid model too, including all cross pairs.
    assert len(Model(live, ["AL", "C", "FE", "VA"], "LIQUID").site_fractions) == 6
    fusion_t, observation = data(records, FUSION, "DH-FCC_A1-LIQUID", ["FCC_A1", "LIQUID"],
                                 101325, disabled=True, count=1)
    temps = [fusion_t.item(), melt, melt+.01, 1200., 2000., 6000., 9999.]
    gap = evaluated(live, "LIQUID", temps, pressure=101325) - evaluated(live, "FCC_A1", temps, pressure=101325)
    assert gap[0, 0] > 0 and np.all(gap[0, 2:] < 0)
    assert abs(gap[0, 1]) < 1e-6
    def melt_gap(t):
        return (evaluated(live, "LIQUID", [t], pressure=101325)
                - evaluated(live, "FCC_A1", [t], pressure=101325))[0, 0]

    root = brentq(melt_gap, HIGH, melt+.01)
    result = {"max_absolute_errors": errors, "crossing_K_at_101325_Pa": root,
              "fusion_J_per_mol_at_933.25_K": gap[1, 0],
              "fusion_minus_Schmidt_J_per_mol": gap[1, 0]-observation.item()}
    result["Bigdeli"] = compare_bigdeli(out, live, parent, records, rows, melt)
    result["FCC"], result["GAS"] = score_fcc_and_gas(
        out, records, rows, lambda t: evaluated(live, "FCC_A1", np.atleast_1d(t)).squeeze(),
        lambda t: evaluated(live, "GAS", np.atleast_1d(t)).squeeze(),
    )
    result["LIQUID"] = compare_liquid(out, live, records)
    assert not check_integrity(live)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("prior", "refstates", "energy-parent", "fcc-parent", "cp-parent", "output"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    args = parser.parse_args()
    out, parent = args.output.resolve(), args.energy_parent.resolve()
    prior = args.prior.read_bytes()
    if digest(prior) != PRIOR_HASH:
        raise ValueError("Expected the installed Fe–C joint-013 XML before Al")
    records = checked_parent(parent, args.fcc_parent, args.cp_parent)
    melting, fcc, shapes, gas, rows, coefficients = inputs_and_models(parent, records)
    summary = json.loads((parent / "summary.json").read_bytes())
    selected = summary["liquid_cases"][PUBLISHED]
    liquid = partial(shifted, shape=shapes[PUBLISHED],
                     **{name: selected[name] for name in ("offset_h", "offset_s")})
    out.mkdir()
    incomplete = out / ".incomplete"
    incomplete.touch()
    (out / "prior.xml").write_bytes(prior)
    bounds = prepare_registry(out, args.refstates, fcc, coefficients, liquid, gas)
    knots = np.unique(np.r_[bounds, melting, T_REF])
    # Test exact knots and neighboring doubles, plus a finite step on each side.
    neighbors = np.r_[np.nextafter(knots, 0), knots, np.nextafter(knots, np.inf), knots-.0001, knots+.0001]
    probes = {"FCC_A1": np.unique(np.r_[1., 4.2, neighbors, np.linspace(LOW, melting, 5001),
                                         [row[0] for row in rows], 9999.]).tolist(),
              "LIQUID": np.unique(np.r_[1., 7.152, T_REF, HIGH, melting, np.linspace(HIGH, 4000, 601)]).tolist(),
              "GAS": np.unique(np.r_[1., 7.152, T_REF, np.linspace(20, 6000, 601)]).tolist()}
    write_json(out / "probes.json", probes)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    subprocess.run([sys.executable, "-c", "import sys; from pathlib import Path; "
                    "from stage_installation import generate; generate(Path(sys.argv[1]))", str(out)],
                   cwd=Path(__file__).resolve().parent, env=env, check=True)
    full_export(out, out / "prior.xml")
    result = check_properties(out, out / "prior.xml", parent, records, fcc, liquid, gas, melting, probes, rows)
    write_json(out / "summary.json", result)
    copyfile(__file__, out / Path(__file__).name)
    copyfile(parent / "manifest.json", out / "energy-parent-manifest.json")
    write_json(out / "manifest.json", {"energy_parent_manifest_sha256": ENERGY_HASH, "versions": {
        name: version(name) for name in ("pycalphad", "pycalphad-xml", "libreCalphad", "espei", "numpy", "scipy")
    }, "files": {
        path.relative_to(out).as_posix(): digest(path.read_bytes())
        for path in sorted(out.rglob("*")) if path.is_file() and path != incomplete
    }})
    incomplete.unlink()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
