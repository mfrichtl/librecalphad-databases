"""Stage the selected Fe–C assessment and fit its near-atmospheric volumes."""

import argparse
from copy import deepcopy
from importlib.metadata import version
import json
from pathlib import Path
from shutil import copyfile
import subprocess

from lxml import etree as ET
import numpy as np
from pycalphad import Database, Model, Workspace, variables as v
from pycalphad_xml.parser import this_dir
from scipy.optimize import minimize_scalar
from symengine import Lambdify, sympify

from fit_pressure import CEMENTITE, COMPONENTS, GRAPHITE, LIQUID, P_REF, SOLIDS
from review_bcc_curvature import digest, write_csv, write_json


BCC, FCC = SOLIDS
SELECTED = "Fe-C-offset-slope-full.xml"
SELECTED_HASH = "aa1b5c3aad1fd1baf636628a679ac59343f37c020b270db09f6d7870ef01357c"
MANIFEST_HASH = "3acbffd523cfc89f34147b868e88c75d3788abfde74ce0ce23df9433bd948fcf"
DATA_REVISION = "c658049c"
DATA_DIR = Path("datasets/2-binary/C-Fe/volume")


def phase(root, name):
    return root.find(f"Phase[@id='{name}']")


def constituents(record):
    return tuple(tuple(site.xpath("Constituent/@refid"))
                 for site in record.findall("ConstituentArray/Site"))


def append(parent, node, level):
    parent[-1].tail = "\n" + "  " * level
    parent.append(node)
    node.tail = "\n" + "  " * (level-1)


def add_parameter(node, kind, sites, expression):
    record = ET.Element("Parameter", type=kind)
    record.text = expression
    ET.SubElement(record, "Order").text = "0"
    array = ET.SubElement(record, "ConstituentArray")
    for index, names in enumerate(sites):
        site = ET.SubElement(array, "Site", refid=str(index))
        for name in names:
            ET.SubElement(site, "Constituent", refid=name)
    append(node, record, 2)
    return record


def transfer(prior, selected):
    """Copy only the reviewed binary records; extend the existing vacancy model."""
    xml = ET.parse(prior)
    root, source = xml.getroot(), ET.parse(selected).getroot()
    names = ("VBBH", "VBBS", "VFCH", "VFCS", "VFCL", "VCEH", "VCES", "VL0H", "VL0S", "VL1H")
    for name in names:
        if root.find(f"Expr[@id='{name}']") is not None:
            raise ValueError(f"Existing symbol would be overwritten: {name}")
        append(root, deepcopy(source.find(f"Expr[@id='{name}']")), 1)
    for name, vacancy in ((BCC, "JVBC"), (FCC, "JVFC")):
        target = phase(root, name)
        model = target.find("Model")
        sites = model.findall("ConstituentArray/Site")
        assert [site.xpath("Constituent/@refid") for site in sites] == [["FE", "VA"], ["VA"]]
        assert model.find("MagneticOrdering") is None
        append(sites[1], ET.Element("Constituent", refid="C"), 5)
        binary = [record for record in phase(source, name).findall("Parameter")
                  if "C" in constituents(record)[1]]
        for record in binary:
            append(target, deepcopy(record), 2)
        occupied_c = next(record for record in binary if record.get("type") == "G")
        reference = "GBCCFE" if name == BCC else "GFCCFE"
        prefix = f"(1.0*{reference}) + "
        assert occupied_c.text.startswith(prefix)
        insertion = occupied_c.text.removeprefix(prefix).strip()
        add_parameter(target, "G", (("VA",), ("C",)), f"{vacancy}VAC + {insertion}")
        add_parameter(target, "G", (("FE", "VA"), ("C",)), f"{vacancy}INT")
    root.replace(phase(root, LIQUID), deepcopy(phase(source, LIQUID)))
    if phase(root, CEMENTITE) is not None:
        raise ValueError("Cementite already exists in the input")
    append(root, deepcopy(phase(source, CEMENTITE)), 1)
    return xml


def export(xml, path):
    for record in xml.findall("Phase/Parameter"):
        if record.sourceline is None:
            ET.indent(record, space="  ", level=2)
    contents = ET.tostring(xml, encoding="utf-8", xml_declaration=False)
    path.write_bytes(b'<?xml version="1.0"?>\n' + contents.replace(b"?><Database", b"?>\n<Database", 1) + b"\n")
    ET.RelaxNG(ET.parse(this_dir / "database.rng")).assertValid(ET.parse(path))
    return Database(path)


def archived_sources(repo, directory):
    from espei.datasets import load_datasets

    patterns = {
        FCC: ("*VM*Ridley1970-fig-1-*.json", "*VM*Onink1993-fig-2-*-single-phase.json"),
        LIQUID: ("*VM*Ogino1984-fig-1-*.json", "*VM*Jimbo1993-table-II-*.json"),
        CEMENTITE: ("*VM*Wood2004-fig-3a-*.json", "*VM*Schneider2007-table-3.json"),
    }
    revision = subprocess.check_output(["git", "-C", str(repo), "rev-parse", DATA_REVISION], text=True).strip()
    names = subprocess.check_output(
        ["git", "-C", str(repo), "ls-tree", "-r", "--name-only", revision, str(DATA_DIR)], text=True,
    ).splitlines()
    sources, provenance = {}, {}

    def read_record(relative):
        data = subprocess.check_output(["git", "-C", str(repo), "show", f"{revision}:{relative}"])
        path = directory / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        provenance[str(relative)] = {"revision": revision, "sha256": digest(path)}
        doc, = load_datasets([path], include_disabled=True)
        return doc

    for name, globs in patterns.items():
        sources[name] = {}
        for relative in map(Path, names):
            if not any(relative.match(pattern) for pattern in globs) or f"-{name}-" not in relative.name:
                continue
            doc = read_record(relative)
            assert doc["phases"] == [name] and doc["output"] == "VM"
            assert doc["source"]["units"] == "m^3/mol atoms"
            sources[name][relative.name] = doc
    assert tuple(map(len, sources.values())) == (11, 10, 3)
    lu = {}
    for name in (*SOLIDS, LIQUID):
        path = Path(f"datasets/1-unary/Fe/volume/FE-VOLUME_MODEL_V0-{name}-Lu2005-pressure-table-1.json")
        doc = read_record(path)
        assert doc["phases"] == [name] and doc["output"] == "VOLUME_MODEL_V0"
        lu[name] = doc["source"]["parameters_si"]
    return sources, lu, provenance


def observations(sources, name):
    result = []
    for filename, doc in sources[name].items():
        conditions = doc["conditions"]
        if name == LIQUID:
            x, = conditions["X_C"]
        elif name == FCC:
            configuration, = doc["solver"]["sublattice_configurations"]
            assert configuration == ["FE", ["C", "VA"]]
            (metal, (interstitial, _)), = doc["solver"]["sublattice_occupancies"]
            assert metal == 1
            x = interstitial / (1 + interstitial)
        else:
            assert doc["solver"]["sublattice_configurations"] == [["FE", "C"]]
            assert doc["solver"]["sublattice_site_ratios"] == [3, 1]
            x = .25
        t = np.atleast_1d(conditions["T"])
        value = np.array(doc["values"]).ravel()
        source = doc["bibtex"]
        for temperature, vm in zip(t, value, strict=True):
            result.append({"phase": name, "dataset": filename, "source": source,
                           "T_K": float(temperature), "P_Pa": conditions["P"],
                           "x_C": x, "observed_cm3_per_mol_atoms": float(vm * 1e6)})
    return result


def liquid_pairs(database, t, x, pressure=P_REF):
    """Internal SUBG fractions at the relaxed, homogeneous liquid state."""
    model = Model(database, COMPONENTS, LIQUID)
    workspace = Workspace(database, COMPONENTS, [LIQUID], {v.P: pressure, v.N: 1.})
    result = []
    for temperature, carbon in zip(t, x, strict=True):
        workspace.conditions.update({v.T: temperature, v.X("C"): carbon})
        result.append([float(y) for y in workspace.get(*model.site_fractions)])
    pairs = np.array(result)
    assert [site.species.name for site in model.site_fractions] == ["CCVAVA", "CFEVAVA", "FEFEVAVA"]
    assert np.all(np.isfinite(pairs))
    return pairs


def linear_volume(rows, base, basis, training):
    measured = np.array([r["observed_cm3_per_mol_atoms"] for r in rows])
    target = measured - base
    datasets = np.array([r["dataset"] for r in rows])
    sources = np.array([r["source"] for r in rows])

    def fit(mask):
        coefficients, _, rank, _ = np.linalg.lstsq(basis[mask], target[mask], rcond=None)
        assert rank == basis.shape[1]
        return coefficients

    coefficients = fit(training)
    fitted = base + basis @ coefficients
    holdouts = []
    for kind, labels in (("alloy", datasets), ("source", sources)):
        for label in np.unique(labels):
            held = labels == label
            mask = training & ~held
            method = "independent_comparison" if not np.any(training & held) else "refit_without_holdout"
            if not mask.any():
                # Reverse the independent FCC comparison, training only on Onink.
                mask = ~held
                method = "reverse_source_comparison"
            cv = fit(mask)
            predict = base[held] + basis[held] @ cv
            holdouts.append({"held": label, "kind": kind, "method": method,
                             "n": int(held.sum()), "coefficients_cm3": cv.tolist(),
                             "baseline_rmse_cm3": float(np.sqrt(np.mean(target[held]**2))),
                             "rmse_cm3": float(np.sqrt(np.mean((predict-measured[held])**2))),
                             "mean_error_cm3": float(np.mean(predict-measured[held]))})
    return coefficients, fitted, holdouts


def cementite_fit(t, measured):
    """Continuous log-volume with vanishing low-T expansion and a transition in slope."""
    def solve(transition):
        low = np.minimum(t, transition) / transition
        high = np.maximum(t-transition, 0) / 100
        design = np.column_stack((np.ones_like(t), low**3, low**4, high, high**2))
        target = np.log(measured)
        coefficients, _, _, _ = np.linalg.lstsq(design, target, rcond=None)
        residual = design @ coefficients - target
        return float(residual @ residual), coefficients, np.exp(design @ coefficients)

    # The bracket is a model choice around the change in slope resolved by
    # the 440, 460, 480 and 500 K Wood points, not an independent observation.
    result = minimize_scalar(lambda knot: solve(knot)[0], bounds=(440., 500.), method="bounded")
    if not result.success:
        raise ValueError(result.message)
    q, coefficients, prediction = solve(result.x)
    return float(result.x), coefficients, prediction, q


def fit_volumes(sources, lu, selected_db, prior):
    prior_xml = ET.parse(prior).getroot()
    unary = {}
    for name in (*SOLIDS, LIQUID):
        node = phase(prior_xml, name)
        v0 = float(node.find("Parameter[@type='V0']").text)
        va = node.find("Parameter[@type='VA']").text
        assert v0 == lu[name]["V0"] and sympify(va) == sympify(lu[name]["VA"].replace("^", "**"))
        unary[name] = (v0, va)
    evidence, rows = {"fixed_Fe": unary}, []
    for name, count in ((FCC, 91), (LIQUID, 112), (CEMENTITE, 32)):
        data = observations(sources, name)
        assert len(data) == count
        t, x, measured = (np.array([r[key] for r in data])
                          for key in ("T_K", "x_C", "observed_cm3_per_mol_atoms"))
        training = np.ones(count, dtype=bool)
        if name == FCC:
            v0, va = unary[name]
            y_va = 1-x/(1-x)
            expansion = np.exp(y_va * Lambdify([v.T], sympify(va))(t))
            base = (1-x)*y_va*v0*1e6*expansion
            basis = x*expansion
            training = np.array(["Ridley" in r["dataset"] for r in data])
            coefficients, prediction, holdout = linear_volume(data, base, basis[:, None], training)
            evidence[name] = {"insertion_v0_cm3_per_mol_formula": float(coefficients[0]),
                              "holdouts": holdout}
        elif name == LIQUID:
            v0, va = unary[name]
            pairs = liquid_pairs(selected_db, t, x)
            basis = pairs[:, 1] / (2 * (pairs @ np.array([1/3, 1/2, 1/3])))
            base = (1-x)*v0*1e6*np.exp(Lambdify([v.T], sympify(va))(t))
            coefficients, prediction, holdout = linear_volume(data, base, basis[:, None], training)
            evidence[name] = {"exchange_cm3_per_mol_pairs": float(coefficients[0]), "holdouts": holdout}
        else:
            training = np.array(["Wood" in r["dataset"] for r in data])
            for row, use in zip(data, training, strict=True):
                if not use:
                    row.update(T_K=None, P_Pa=None)
            knot, coefficients, fitted, q = cementite_fit(t[training], measured[training])
            base = np.full(count, measured[~training].item())
            prediction = np.full(count, np.nan)
            prediction[training] = fitted  # Schneider reported no temperature.
            evidence[name] = {"transition_K": knot, "log_volume_coefficients": coefficients.tolist(),
                              "Q_log_volume": q}
        for row, use, vb, vm in zip(data, training, base, prediction, strict=True):
            row.update(role="fit" if use else "comparison", baseline_cm3_per_mol_atoms=float(vb),
                       prediction_cm3_per_mol_atoms=float(vm) if np.isfinite(vm) else None)
        evidence[name]["fit_rmse_cm3_per_mol_atoms"] = float(
            np.sqrt(np.mean((prediction[training]-measured[training])**2))
        )
        evidence[name]["baseline_rmse_cm3_per_mol_atoms"] = float(
            np.sqrt(np.mean((base[training]-measured[training])**2))
        )
        rows.extend(data)
    return evidence, rows


def install_volumes(xml, evidence):
    root = xml.getroot()
    add_parameter(phase(root, FCC), "V0", (("FE",), ("C",)),
                  repr(evidence[FCC]["insertion_v0_cm3_per_mol_formula"]*1e-6))
    (exchange,) = [record for record in phase(root, LIQUID).findall("Parameter[@type='MQMX']")
                   if record.findtext("Exponents") == "0 0 0 0"]
    coefficient = evidence[LIQUID]["exchange_cm3_per_mol_pairs"]*1e-6
    exchange.text = f"{exchange.text}+({coefficient!r})*(P-101325)"
    node = phase(root, CEMENTITE)
    record = node.find("Parameter[@type='V0']")
    a, b, c, d, e = evidence[CEMENTITE]["log_volume_coefficients"]
    knot = evidence[CEMENTITE]["transition_K"]
    record.text = repr(4e-6*np.exp(a).item())
    va = add_parameter(node, "VA", (("FE",), ("C",)), None)
    u = f"(T/{knot!r})"
    w = f"((T-{knot!r})/100)"
    end = (600-knot)/100
    end_value = b+c+d*end+e*end**2
    end_slope = (d+2*e*end)/100
    ET.SubElement(va, "Interval", attrib={"in": "T", "lower": "0", "upper": repr(knot)}).text = (
        f"({b!r})*{u}**3+({c!r})*{u}**4"
    )
    ET.SubElement(va, "Interval", attrib={"in": "T", "lower": repr(knot), "upper": "600"}).text = (
        f"({b+c!r})+({d!r})*{w}+({e!r})*{w}**2"
    )
    ET.SubElement(va, "Interval", attrib={"in": "T", "lower": "600"}).text = (
        f"({end_value!r})+({end_slope!r})*(T-600)"
    )


def run(prior, selected, repo, output):
    if digest(selected / "manifest.json") != MANIFEST_HASH or (selected / ".incomplete").exists():
        raise ValueError("Expected the completed full-Lobo-weight joint-013 bundle")
    manifest = json.loads((selected / "manifest.json").read_text())
    if (manifest["completion_status"] != "complete" or digest(selected / SELECTED) != SELECTED_HASH
            or manifest["files"][SELECTED]["sha256"] != SELECTED_HASH):
        raise ValueError("Unexpected joint-013 XML")
    output.mkdir()
    (output / ".incomplete").touch()
    prior_copy = output / "prior-LC-steels-thermo.xml"
    selected_copy = output / SELECTED
    copyfile(prior, prior_copy)
    copyfile(selected / SELECTED, selected_copy)
    copyfile(selected / "manifest.json", output / "joint-013-manifest.json")
    sources, lu, provenance = archived_sources(repo, output / "ESPEI-datasets")
    xml = transfer(prior_copy, selected_copy)
    export(xml, output / "atmospheric.xml")
    evidence, rows = fit_volumes(sources, lu, Database(selected_copy), prior_copy)
    install_volumes(xml, evidence)
    export(xml, output / "LC-steels-thermo.xml")
    evidence.update(pycalphad=version("pycalphad"), prior_sha256=digest(prior_copy),
                    joint013_sha256=SELECTED_HASH, sources=provenance)
    write_json(output / "volume-fit.json", evidence)
    write_csv(output / "volume-rows.csv", rows)
    copyfile(Path(__file__), output / Path(__file__).name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("prior", "selected", "datasets", "output"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    args = parser.parse_args()
    run(args.prior, args.selected, args.datasets, args.output)
