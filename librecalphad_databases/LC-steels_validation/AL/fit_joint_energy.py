"""Fit the common Gibbs reference of FCC, liquid, and neutral atomic aluminum."""

import argparse
from base64 import b64encode
from collections import Counter
from functools import partial
from html import escape
from importlib.metadata import version
import json
from pathlib import Path

import numpy as np
from scipy.constants import atomic_mass, c, h, k
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

from bigdeli_baseline import evaluate_bigdeli_fcc
from fcc_dilation import AL, HIGH, INPUTS, LOW, DilationInputs, acoustic_and_einstein, dilation_increment
from fit_fcc_dilation import (
    BIGDELI, BIGDELI_EQUATIONS, CP, CV_DILATION_EQUATIONS, DH, INPUT_EQUATION, R,
    benchmark_details, candidate_rows, digest, metrics, ordinates, verify_manifest, write_csv, write_json,
)


THERMO = AL / "non-equilibrium-thermochemical"
FCC, LIQUID, GAS = (THERMO / name for name in ("FCC_A1", "LIQUID", "GAS"))
EVAL = AL / "evaluated"
FREEZING = EVAL / "AL-FREEZING_T-FCC_A1-LIQUID-BIPM-ITS90.json"
MASS = EVAL / "AL-ATOMIC_MASS-GAS-CIAAW-Al27.json"
FUSION = EVAL / "AL-DH-FCC_A1-LIQUID-Schmidt1970-table-1-measured.json"
HE = EVAL / "AL-GIBBS_MODEL_EINSTEIN_TEMPERATURE-LIQUID-He2021-table-4.json"
FCC_S = FCC / "SM/AL-SM-FCC_A1-CODATA1989.json"
ATOMIZATION = GAS / "HM_FORM/AL-HM_FORM-GAS-CODATA1989.json"
GAS_S = GAS / "SM/AL-SM-GAS-CODATA1989.json"
LEVELS = GAS / "LEVELS/AL-LEVEL_WAVENUMBER-GAS-NISTASD-v5.12-AlI.json"
MCDONALD = LIQUID / "DH/AL-DH-LIQUID-McDonald1967-table-III.json"
LEITNER = LIQUID / "DH/AL-DH-LIQUID-Leitner2017-fig-3-pulse-heating.json"
SCHMIDT_CP = LIQUID / "CPM/AL-CPM-LIQUID-Schmidt1970-table-2.json"
JANAF = {key: GAS / f"{key}/AL-{key}-GAS-JANAF-Al005.json" for key in ("CPM", "DH", "SM", "GM_H298_OVER_T")}
BOILING = AL / "equilibrium-thermochemical/AL-GM_VAP-LIQUID-GAS-JANAF-Al001.json"
VAPORIZATION = AL / "equilibrium-thermochemical/AL-HM_VAP-LIQUID-GAS-JANAF-Al001.json"
EXTRA_INPUTS = (FREEZING, MASS, FUSION, HE, FCC_S, ATOMIZATION, GAS_S, LEVELS,
                MCDONALD, LEITNER, SCHMIDT_CP, *JANAF.values(), BOILING, VAPORIZATION)
T_REF = 298.15
P_REF = 100000
DROP_SCALE = 200.0  # J/mol; a review weight, not a measurement uncertainty.
BASIS = "J/(mol Al K), per mole of Al atoms; original reported temperatures, no conversion"
PUBLISHED = "Published-gap fit"
FUSION_ONLY = "Fusion-pinned control"
CP_TUNED = "Cp-tuned-gap comparison"
COLORS = {PUBLISHED: "C0-", FUSION_ONLY: "C2--", CP_TUNED: "C4-."}


def data(records, path, output, phases, pressure, *, disabled=False, count=None):
    record = records[path]
    t = np.asarray(record["conditions"]["T"], dtype=float)
    y = np.asarray(record["values"], dtype=float)
    if (record["output"] != output or record["phases"] != phases
            or record.get("disabled", False) != disabled or record["conditions"]["P"] != pressure
            or t.ndim != 1 or not t.size or y.shape != (1, len(t), 1)
            or (count is not None and len(t) != count)
            or not np.all(np.isfinite(t)) or not np.all(np.isfinite(y))):
        raise ValueError(f"Unexpected aluminum source: {path}")
    return t, y[0, :, 0]


def reference_check(record, phase, temperature):
    if (record["source"]["reference_phase"], record["source"]["reference_temperature_K"]) != (phase, temperature):
        raise ValueError(f"Unexpected reference: {record['reference']}")


def fcc_cp(t, inputs, terms):
    # The energy review alone extends 0.223 K beyond the last observation.
    at = np.minimum(t, HIGH)
    cv, _ = acoustic_and_einstein(at, terms, R)
    return cv + dilation_increment(cv, inputs.evaluate(at)[-1])


def fcc_properties(t, cp, knots, s298, melting):
    t = np.asarray(t, dtype=float)
    if not np.all((LOW <= t) & (t <= melting)):
        raise ValueError("FCC energy evaluation is outside the reviewed range")
    lower, upper = min(T_REF, t.min()), max(T_REF, t.max())
    edges = np.unique(np.r_[T_REF, t.ravel(), knots[(lower < knots) & (knots < upper)]])
    nodes, weights = np.polynomial.legendre.leggauss(12)
    half = np.diff(edges) / 2
    grid = (edges[:-1] + half)[:, None] + half[:, None] * nodes
    capacity = cp(grid)
    h_sum = np.r_[0., np.cumsum(half * (capacity @ weights))]
    s_sum = np.r_[0., np.cumsum(half * ((capacity / grid) @ weights))]
    ref, row = np.searchsorted(edges, T_REF), np.searchsorted(edges, t)
    enthalpy = h_sum[row] - h_sum[ref]
    entropy = s298 + (s_sum[row] - s_sum[ref])
    return enthalpy - t * entropy, enthalpy, entropy, cp(t)


def liquid_shape(t, theta, gamma, a, b, c_term):
    t = np.asarray(t, dtype=float)
    x = theta / t
    q = np.exp(-x)
    log_factor = np.log1p(-q)
    gap = a - b*t + c_term*t*np.log(t)
    population = expit(-gap/(R*t))
    gap_h = a - c_term*t
    gibbs = 1.5*R*theta + 3*R*t*log_factor - gamma*t*t/2 - R*t*np.logaddexp(0, -gap/(R*t))
    enthalpy = 1.5*R*theta + 3*R*theta*q/(1-q) + gamma*t*t/2 + population*gap_h
    cp = 3*R*x*x*q/(1-q)**2 + gamma*t - c_term*population + population*(1-population)*gap_h**2/(R*t*t)
    return gibbs, enthalpy, (enthalpy-gibbs)/t, cp


def shifted(t, shape, offset_h, offset_s):
    g, enthalpy, entropy, cp = shape(t)
    return g + offset_h - t*offset_s, enthalpy + offset_h, entropy + offset_s, cp


def liquid_offsets(shape, drop_t, observed, fusion_t, fusion_h, fusion_scale, melting, fcc, *, pin_fusion):
    """Solve the affine fit under exact equality of liquid and FCC G at melting."""
    drop_target = observed - shape(drop_t)[1]
    fusion_target = fusion_h + fcc(fusion_t)[1] - shape(fusion_t)[1]
    if pin_fusion:
        offset_h = fusion_target
    else:
        offset_h = ((drop_target.mean() / DROP_SCALE**2 + fusion_target / fusion_scale**2)
                    / (1 / DROP_SCALE**2 + 1 / fusion_scale**2))
    offset_s = (shape(melting)[0] + offset_h - fcc(melting)[0]) / melting
    drop_norm = np.mean(((offset_h - drop_target) / DROP_SCALE)**2)
    fusion_norm = ((offset_h - fusion_target) / fusion_scale)**2
    return dict(offset_h=float(offset_h), offset_s=float(offset_s)), {
        "drop_term": float(drop_norm), "fusion_term": float(fusion_norm), "sum": float(drop_norm + fusion_norm),
        "McDonald_only_offset_H_J_mol": float(drop_target.mean()), "fusion_only_offset_H_J_mol": float(fusion_target),
    }


def gas_shape(t, pressure, levels, degeneracy, mass):
    t = np.asarray(t, dtype=float)
    energy = levels / t[..., None]
    weights = degeneracy * np.exp(-energy)
    z = weights.sum(axis=-1)
    mean = (weights*energy).sum(axis=-1)/z
    variance = (weights*(energy-mean[..., None])**2).sum(axis=-1)/z
    log_partition = 1.5*np.log(2*np.pi*mass*k*t/h**2) + np.log(k*t/P_REF) + np.log(z)
    enthalpy = R*t*(2.5+mean)
    gibbs = -R*t*log_partition + R*t*np.log(pressure/P_REF)
    return gibbs, enthalpy, (enthalpy-gibbs)/t, R*(2.5+variance)


def check_thermal_identities(model, temperatures):
    rows = []
    for t in temperatures:
        step = 0.01
        before, at, after = (model(x) for x in (t-step, t, t+step))
        ds = (after[2]-before[2]) / (2*step)
        dh = (after[1]-before[1]) / (2*step)
        dg = (after[0]-before[0]) / (2*step)
        errors = [at[0]-at[1]+t*at[2], dg+at[2], dh-at[3], t*ds-at[3]]
        np.testing.assert_allclose(errors, 0, atol=1e-5, rtol=0)
        rows.append((t, *errors))
    return rows


def copy_inputs(out, datasets, dilation_parent, cp_parent):
    paths = (*CP, *(entry[0] for entry in DH.values()), *INPUTS, *BIGDELI.values())
    parents = {"fcc": dilation_parent, "cp": cp_parent}
    evidence = {tag: verify_manifest(directory) for tag, directory in parents.items()}
    files = {}
    for path in (*paths, *EXTRA_INPUTS):
        relative = Path("inputs") / path
        origin = dilation_parent / relative if path in paths else datasets / path
        raw = origin.read_bytes()
        if path in paths and digest(raw) != evidence["fcc"][1][relative.as_posix()]:
            raise ValueError(f"FCC parent source changed: {path}")
        files[relative] = (origin, raw)
    for path in (HE, LEVELS, SCHMIDT_CP, MCDONALD):
        relative = Path("inputs") / path
        if digest(files[relative][1]) != evidence["cp"][1][relative.as_posix()]:
            raise ValueError(f"Liquid/gas input no longer matches the Cp parent: {path}")
    here = Path(__file__).parent
    for name in ("fcc_dilation.py", "fcc_volume.py", "bigdeli_baseline.py"):
        if digest((here / name).read_bytes()) != evidence["fcc"][1][name]:
            raise ValueError(f"FCC evaluator no longer matches the parent: {name}")
    for tag, selections in (("fcc", ("fcc-dilation/candidate.json",)),
                            ("cp", ("liquid-control/candidate.json", "liquid-expanded/candidate.json"))):
        directory = parents[tag]
        raw_manifest, hashes = evidence[tag]
        files[Path("parents") / tag / "manifest.json"] = (directory / "manifest.json", raw_manifest)
        for name in selections:
            raw = (directory / name).read_bytes()
            if digest(raw) != hashes[name]:
                raise ValueError(f"Parent candidate changed: {name}")
            files[Path("parents") / tag / name] = (directory / name, raw)
    for name in (Path(__file__).name, "fcc_dilation.py", "fcc_volume.py", "bigdeli_baseline.py",
                 "fit_fcc_dilation.py", "fcc-model-selection.md"):
        files[Path(name)] = (here / name, (here / name).read_bytes())
    for path, (_, raw) in files.items():
        destination = out / path
        destination.parent.mkdir(exist_ok=True, parents=True)
        destination.write_bytes(raw)
    return files


def inputs_and_models(out, records):
    melt_t, melt_value = data(records, FREEZING, "FREEZING_T", ["FCC_A1", "LIQUID"], 101325, disabled=True, count=1)
    melting = float(melt_value.item())
    if melting != melt_t.item() or not HIGH < melting < HIGH + .25:
        raise ValueError("Expected the ITS-90 Al fixed point just above the parent interval")
    t, s = data(records, FCC_S, "SM", ["FCC_A1"], P_REF, disabled=True, count=1)
    if t.item() != T_REF:
        raise ValueError("Expected FCC entropy at the reference temperature")
    dilation = DilationInputs(out / "inputs")
    parent = json.loads((out / "parents/fcc/fcc-dilation/candidate.json").read_bytes())
    terms = parent["coefficients"]["symbolic"]
    if (set(terms) != {"theta_A", "theta_E", "w", "gamma_e"} or parent["outcome"] != "converged"
            or not parent["numerically_valid"] or parent["provenance"]["gas_constant_J_per_mol_K"] != R
            or parent["provenance"]["normalization_basis"] != BASIS):
        raise ValueError("Unexpected FCC dilation parent")
    rows = candidate_rows(parent)
    archived = Counter((t, y, records[p]["reference"]) for p in CP
                       for t, y in zip(*ordinates(records[p], "CPM"), strict=True))
    if Counter(rows) != archived:
        raise ValueError("The FCC Cp observations do not match the parent")
    cp = partial(fcc_cp, inputs=dilation, terms=terms)
    fcc = partial(fcc_properties, cp=cp, knots=np.r_[dilation.knots, HIGH], s298=s.item(), melting=melting)
    np.testing.assert_allclose(cp(np.array([t for t, _, _ in rows])), parent["predictions"], rtol=3e-11, atol=1e-11)

    cp_data = data(records, SCHMIDT_CP, "CPM", ["LIQUID"], 101325, count=17)
    he = records[HE]["source"]["coefficients"]
    fixed_liquid = (he["theta_E_K"], he["gamma_J_per_mol_K2"], he["B"], he["C_J_per_mol_K"])
    shapes = {}
    for label, candidate in ((PUBLISHED, "liquid-control"), (CP_TUNED, "liquid-expanded")):
        raw = json.loads((out / "parents/cp" / candidate / "candidate.json").read_bytes())
        saved = raw["coefficients"]
        theta, gamma, b, c_term = fixed_liquid
        a = saved["two-state"]["A"]
        used = raw["provenance"]["evaluation"]
        if (b != "R" or saved != {"einstein": {"theta": theta}, "symbolic": {"gamma_e": gamma},
                                  "two-state": {"A": a, "B": R, "C": c_term}}
                or (label == PUBLISHED and a != he["A_J_per_mol"])
                or not raw["numerically_valid"] or raw["outcome"] != ("not_optimized" if label == PUBLISHED else "converged")
                or raw["provenance"]["normalization_basis"] != BASIS or any(used["synthetic"])
                or Counter(zip(*cp_data, strict=True)) != Counter(zip(used["temperature"], used["observed_Cp"], strict=True))):
            raise ValueError(f"Unexpected liquid Cp parent: {candidate}")
        shapes[label] = partial(liquid_shape, theta=theta, gamma=gamma, a=a, b=R, c_term=c_term)
        np.testing.assert_allclose(shapes[label](used["temperature"])[3], raw["predictions"], rtol=3e-11)
    _, wave = data(records, LEVELS, "LEVEL_WAVENUMBER", ["GAS"], 101325, disabled=True, count=114)
    j = np.asarray(records[LEVELS]["J"], dtype=float)
    _, mass = data(records, MASS, "ATOMIC_MASS", ["GAS"], -1, disabled=True, count=1)
    if (records[MASS]["source"]["units"] != "Da per atom" or mass.item() <= 0
            or j.shape != wave.shape or list(j[wave == 0]) != [0.5] or not np.all(np.diff(wave) >= 0)
            or len(set(zip(wave, j, strict=True))) != len(wave)
            or not np.all(wave < records[LEVELS]["first_ionization_limit_cm_1"])
            or not np.all((j >= 0) & (2*j == np.round(2*j)))):
        raise ValueError("Unexpected neutral Al I partition inputs")
    shape = partial(gas_shape, levels=wave*(100*h*c/k), degeneracy=2*j+1, mass=mass.item()*atomic_mass)
    t, atomization = data(records, ATOMIZATION, "HM_FORM", ["GAS"], P_REF, disabled=True, count=1)
    reference_check(records[ATOMIZATION], "FCC_A1", T_REF)
    if t.item() != T_REF:
        raise ValueError("Expected atomization at the reference temperature")
    gas_h = atomization.item() - shape(T_REF, P_REF)[1]
    gas = partial(shifted, shape=partial(shape, pressure=P_REF), offset_h=gas_h, offset_s=0.)
    return melting, fcc, shapes, gas, rows, {
        "FCC_shape": terms, "FCC_S298_J_mol_K": s.item(), "FCC_H298_J_mol": 0.,
        "liquid_shapes": {label: func.keywords for label, func in shapes.items()},
        "gas_offset_H_J_mol": gas_h, "gas_offset_S_J_mol_K": 0., "gas_mass_Da": mass.item(),
        "gas_level_count": len(wave), "atomization_J_mol": atomization.item(),
        "atomization_reported_limit_J_mol": records[ATOMIZATION]["reported_uncertainty"][0],
    }


def score_liquid(records, out, melting, fcc, shapes):
    drops = data(records, MCDONALD, "DH", ["LIQUID"], 101325, count=10)
    leitner = data(records, LEITNER, "DH", ["LIQUID"], 230000, count=19)
    cp_obs = data(records, SCHMIDT_CP, "CPM", ["LIQUID"], 101325, count=17)
    fusion_t, fusion_h = data(records, FUSION, "DH-FCC_A1-LIQUID", ["FCC_A1", "LIQUID"], 101325,
                              disabled=True, count=1)
    fusion_t, fusion_h = fusion_t.item(), fusion_h.item()
    fusion_scale = records[FUSION]["source"]["reported_plus_minus_J_per_mol_Al"]
    for path in (MCDONALD, LEITNER):
        reference_check(records[path], "FCC_A1", T_REF)
    if fusion_t != HIGH or fusion_scale <= 0 or not np.all(drops[0] > melting):
        raise ValueError("Unexpected conditions for fusion or liquid enthalpy")
    results, models, comparisons = {}, {}, []
    datasets = (
        ("McDonald liquid", "fit for weighted cases", 101325, "H(liquid,T)-H(FCC,298.15 K)", drops, 1),
        ("Leitner liquid", "whole-source holdout", 230000, "H(liquid,T)-H(FCC,nominal 298.15 K)", leitner, 1),
        ("Schmidt liquid", "Cp check; earlier objective for Cp-tuned gap", 101325, "Cp", cp_obs, 3),
    )
    for label in COLORS:
        shape = shapes[CP_TUNED if label == CP_TUNED else PUBLISHED]
        offsets, objective = liquid_offsets(shape, *drops, fusion_t, fusion_h, fusion_scale, melting, fcc,
                                            pin_fusion=label == FUSION_ONLY)
        model = models[label] = partial(shifted, shape=shape, **offsets)
        residual_g = model(melting)[0]-fcc(melting)[0]
        np.testing.assert_allclose(residual_g, 0, atol=1e-8, rtol=0)
        fusion_pred = model(fusion_t)[1]-fcc(fusion_t)[1]
        scores = {}
        for group, role, p, observable, (t, observed), index in datasets:
            predicted = model(t)[index]
            scores[group] = metrics(observed, predicted)
            if group == "McDonald liquid" and label == FUSION_ONLY:
                role = "check in fusion-pinned case"
            comparisons.extend((group, role, label, p, observable, x, y, z, z-y)
                               for x, y, z in zip(t, observed, predicted, strict=True))
        t, y = drops
        shape_h = shape(t)[1]
        scores["McDonald within-liquid slope"] = metrics(y[1:]-y[0], shape_h[1:]-shape_h[0])
        comparisons.extend(("McDonald slope", "reuses drops; diagnostic", label, 101325,
                            f"H(liquid,T)-H(liquid,{t[0]} K)", x, y0, y1, y1-y0)
                           for x, y0, y1 in zip(t[1:], y[1:]-y[0], shape_h[1:]-shape_h[0], strict=True))
        comparisons.append(("Schmidt fusion", "anchor", label, 101325, "H(liquid,T)-H(FCC,T)",
                            fusion_t, fusion_h, fusion_pred, fusion_pred-fusion_h))
        results[label] = {
            **offsets, "objective": objective, "metrics": scores,
            "fusion_J_mol_at_reported_T": float(fusion_pred), "fusion_residual_J_mol": float(fusion_pred-fusion_h),
            "fusion_J_mol_at_ITS90_T": float(model(melting)[1]-fcc(melting)[1]),
            "entropy_of_fusion_J_mol_K_at_ITS90_T": float(model(melting)[2]-fcc(melting)[2]),
            "G_liquid_minus_FCC_J_mol_at_ITS90_T": float(residual_g),
        }
    write_csv(out / "liquid-observations.csv", ("source", "role", "case", "P_Pa", "observable", "T_K",
                                                "observed_SI", "predicted_SI", "residual_SI"), comparisons)
    return models, results, datasets


def score_fcc_and_gas(out, records, rows, fcc, gas):
    fcc_results, gas_results, rows_out = {}, {}, []
    for label, (path, reference, count) in DH.items():
        reference_check(records[path], "FCC_A1", reference)
        t, y = ordinates(records[path], "DH")
        if t.size != count:
            raise ValueError(f"Unexpected FCC enthalpy coverage: {label}")
        predicted = fcc(t)[1]-fcc(reference)[1]
        fcc_results[label] = metrics(y, predicted)
        rows_out.extend(("FCC_A1", label, "DH", t0, 101325, reference, y0, y1, y1-y0)
                        for t0, y0, y1 in zip(t, y, predicted, strict=True))
    t, y, source = zip(*rows, strict=True)
    predicted = fcc(np.asarray(t))[3]
    fcc_results["Cp rows inherited"] = metrics(np.array(y), predicted)
    rows_out.extend(("FCC_A1", label, "CPM", t0, 101325, "", y0, y1, y1-y0)
                    for label, t0, y0, y1 in zip(source, t, y, predicted, strict=True))
    for output, path in JANAF.items():
        temps, observed = data(records, path, output, ["GAS"], P_REF, disabled=True)
        if output in ("DH", "GM_H298_OVER_T"):
            reference_check(records[path], "GAS", T_REF)
        valid = temps > 0
        temps, observed = temps[valid], observed[valid]
        g, enthalpy, entropy, cp = gas(temps)
        gas_ref = gas(T_REF)[1]
        predicted = {"CPM": cp, "SM": entropy, "DH": enthalpy-gas_ref, "GM_H298_OVER_T": (gas_ref-g)/temps}[output]
        reference = T_REF if output in ("DH", "GM_H298_OVER_T") else ""
        gas_results[output] = metrics(observed, predicted)
        rows_out.extend(("GAS", "JANAF Al-005", output, tx, P_REF, reference, y0, y1, y1-y0)
                        for tx, y0, y1 in zip(temps, observed, predicted, strict=True))
    _, entropy = data(records, GAS_S, "SM", ["GAS"], P_REF, disabled=True, count=1)
    gas_results["CODATA S298 comparison"] = {
        "observed_J_mol_K": entropy.item(), "predicted_J_mol_K": float(gas(T_REF)[2]),
    }
    write_csv(out / "fcc-and-gas-observations.csv", ("phase", "source", "observable", "T_K", "P_Pa",
                                                    "T_reference_K", "observed_SI", "predicted_SI",
                                                    "residual_SI"), rows_out)
    return fcc_results, gas_results


def property_grids(out, records, t_cp, melting, fcc, models, gas):
    properties = []
    gas_grid = np.unique(np.r_[np.linspace(100, 6000, 401), T_REF])
    fcc_grid = np.unique(np.r_[np.linspace(LOW, HIGH, 501), T_REF, melting])
    for phase, name, model, grid, p in (
        ("FCC_A1", "Fixed dilation", fcc, fcc_grid, 101325),
        ("GAS", "Al I partition", gas, gas_grid, P_REF),
        *(("LIQUID", label, model, np.unique(np.r_[melting, np.linspace(HIGH, 1647.2, 501)]), 101325)
          for label, model in models.items()),
    ):
        properties.extend((phase, name, p, t, *values)
                          for t, *values in zip(grid, *model(grid), strict=True))
    write_csv(out / "properties.csv", ("phase", "case", "P_Pa", "T_K", "G_J_mol", "H_J_mol",
                                       "S_J_mol_K", "Cp_J_mol_K"), properties)
    # Align the enthalpy zero, applying the same constant to G, without shifting S.
    comparison = []
    keys = ("GM_J_per_mol", "HM_J_per_mol", "SM_J_per_mol_K", "CPM_J_per_mol_K")
    benchmark_grid = fcc_grid[fcc_grid <= HIGH]
    reference = np.asarray(fcc(benchmark_grid))
    for label, path in BIGDELI.items():
        evaluated = evaluate_bigdeli_fcc(out / "inputs" / path, benchmark_grid)
        baseline = np.array([evaluated[key] for key in keys])
        h298 = evaluate_bigdeli_fcc(out / "inputs" / path, [T_REF])[keys[1]][0]
        baseline[:2] -= h298
        comparison.extend((label, t, t < T_REF, *base, *al, *(al-base))
                          for t, base, al in zip(benchmark_grid, baseline.T, reference.T, strict=True))
    write_csv(out / "bigdeli-energy.csv", ("benchmark_1bar", "T_K", "analytic_extension_below_298",
                                          *("benchmark_" + x for x in keys),
                                          *("fcc_" + x for x in keys), *("fcc_minus_benchmark_" + x for x in keys)),
              comparison)
    return benchmark_details(out, records, t_cp)


def boiling_check(records, liquid, gas):
    t, delta_g = data(records, BOILING, "GM_VAP", ["LIQUID", "GAS"], P_REF, disabled=True, count=1)
    ht, delta_h = data(records, VAPORIZATION, "HM_VAP", ["LIQUID", "GAS"], P_REF, disabled=True, count=1)
    if t.item() != ht.item() or delta_g.item() != 0:
        raise ValueError("Inconsistent JANAF boiling comparison")
    temperature = t.item()

    def gap(t):
        return gas(t)[0]-liquid(t)[0]

    interval = (1647.2, 4000.)
    root = brentq(gap, *interval) if gap(interval[0])*gap(interval[1]) < 0 else None
    return {
        "role": "extrapolation-only comparison, not an independent validation or fit input",
        "P_Pa": P_REF, "JANAF_coexistence_K": temperature, "JANAF_H_vap_J_mol": delta_h.item(),
        "G_gas_minus_liquid_J_mol_at_JANAF_T": float(gap(temperature)),
        "root_bracket_K": interval, "predicted_crossing_K": root,
        "model_H_vap_J_mol_at_JANAF_T": float(gas(temperature)[1]-liquid(temperature)[1]),
    }


def figures(out, records, rows, liquid_inputs, fcc, models, gas):
    import matplotlib.pyplot as plt

    def panel(axes, title, unit, t, observed, curves, residuals):
        upper, lower = axes
        for grid, model_t, style, label in curves:
            upper.plot(grid, model_t, style, label=label)
        upper.scatter(t, observed, s=13, color="0.2", label="Reported observations", zorder=3)
        for predicted, color in residuals:
            lower.scatter(t, predicted-observed, s=12, color=color)
        upper.set(title=title, ylabel=unit)
        upper.legend(fontsize=7)
        lower.axhline(0, color="0.6", linewidth=.8)
        lower.set(xlabel="Temperature (K)", ylabel="Residual")

    fig, axes = plt.subplots(2, 3, figsize=(16, 7), layout="constrained")
    for column, (label, _, pressure, _, (t, obs), index) in enumerate(liquid_inputs):
        grid = np.linspace(t.min(), t.max(), 401)
        scale, unit = (1000., "kJ/mol") if index == 1 else (1., "J/(mol·K)")
        curves = [(grid, model(grid)[index]/scale, COLORS[case], case) for case, model in models.items()]
        residuals = [(model(t)[index]/scale, COLORS[case][:2]) for case, model in models.items()]
        panel(axes[:, column], f"{label} ({pressure/100000:g} bar)", unit, t, obs/scale, curves, residuals)
    fig.savefig(out / "liquid.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(16, 7), layout="constrained")
    for column, (label, (path, ref, _)) in enumerate(DH.items()):
        t, y = ordinates(records[path], "DH")
        t_grid = np.linspace(t.min(), t.max(), 301)
        origin = fcc(ref)[1]
        panel(axes[:, column], f"{label} (FCC zero at {ref:g} K)", "kJ/mol",
              t, y/1000, [(t_grid, (fcc(t_grid)[1]-origin)/1000, "C0-", "Fixed dilation")],
              [((fcc(t)[1]-origin)/1000, "C0")])
    t, y, _ = zip(*rows, strict=True)
    grid = np.unique(np.r_[np.linspace(LOW, HIGH, 501), T_REF])
    curves = [(grid, fcc(grid)[3], "C0-", "Fixed dilation")]
    for (label, path), style in zip(BIGDELI.items(), ("C2--", "C3-."), strict=True):
        curves.append((grid, evaluate_bigdeli_fcc(out / "inputs" / path, grid)["CPM_J_per_mol_K"],
                       style, f"{label}, 1 bar"))
    panel(axes[:, 2], "Inherited FCC Cp rows", "J/(mol·K)", np.array(t), np.array(y), curves,
          [(fcc(np.array(t))[3], "C0")])
    fig.savefig(out / "fcc.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    for ax, (key, path) in zip(axes.flat, JANAF.items(), strict=True):
        t, y = data(records, path, key, ["GAS"], P_REF, disabled=True)
        positive = t > 0
        t, y = t[positive], y[positive]
        grid = np.linspace(t.min(), t.max(), 601)
        g, enthalpy, entropy, cp = gas(grid)
        h298 = gas(T_REF)[1]
        predicted, label, scale = {
            "CPM": (cp, "Cp, J/(mol·K)", 1.), "SM": (entropy, "S, J/(mol·K)", 1.),
            "DH": (enthalpy-h298, "H(T) − H(298.15 K), kJ/mol", 1000.),
            "GM_H298_OVER_T": ((h298-g)/grid, "−[G(T) − H(298.15 K)]/T, J/(mol·K)", 1.),
        }[key]
        ax.plot(grid, predicted/scale, color="C0", label="Al I partition")
        ax.plot(t, y/scale, "C2--", label="JANAF (evaluated)")
        ax.set(xlabel="Temperature (K)", ylabel=label)
        ax.legend(fontsize=8)
    fig.savefig(out / "gas.png", dpi=150)
    plt.close(fig)


def report(out, summary):
    def paragraph(text):
        return f"<p>{escape(text)}</p>"

    def table(headers, rows):
        head = "".join(f"<th>{escape(x)}</th>" for x in headers)
        body = ["<tr>" + "".join(f"<td>{escape(str(x))}</td>" for x in row) + "</tr>" for row in rows]
        return f"<table><tr>{head}</tr>{''.join(body)}</table>"

    primary = summary["liquid_cases"][PUBLISHED]
    gas = summary["gas_1bar"]
    boiling = summary["boiling_extrapolation"]
    crossing = boiling["predicted_crossing_K"]
    boiling_result = f"{crossing:.2f} K" if crossing is not None else "unbracketed"
    parts = [
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>Joint Gibbs fit of Al</title>',
        '<style>body{max-width:1300px;margin:2em auto;font:16px system-ui}img{width:100%}'
        'table{border-collapse:collapse}th,td{padding:.4em;border:1px solid #aaa}pre{white-space:pre-wrap}</style>',
        "<h1>Aluminum: joint Gibbs reference fit</h1>",
        paragraph("Detached FCC, two-state liquid, and neutral atomic gas. The common zero is H_FCC(298.15 K)=0. "
                  "The fit adjusts only the Gibbs reference terms. No vacancy term or Chen–Sundman melt term. "
                  "The 337 FCC and 17 liquid Cp rows remain at their original temperatures; no Cp refit."),
        table(("Case", "McDonald liquid RMSE (kJ/mol)", "Within-liquid RMSE (kJ/mol)",
               "Schmidt fusion residual (J/mol)", "Schmidt liquid Cp RMSE (J/(mol·K))", "Leitner RMSE (kJ/mol)"),
              ((label, f"{entry['metrics']['McDonald liquid']['rmse']/1000:.4f}",
                f"{entry['metrics']['McDonald within-liquid slope']['rmse']/1000:.4f}",
                f"{entry['fusion_residual_J_mol']:+.1f}", f"{entry['metrics']['Schmidt liquid']['rmse']:.4f}",
                f"{entry['metrics']['Leitner liquid']['rmse']/1000:.4f}")
               for label, entry in summary["liquid_cases"].items())),
        paragraph(f"The published-gap fit gives {primary['fusion_J_mol_at_reported_T']/1000:.4f} kJ/mol "
                  "at the reported fusion temperature. At 1 bar, the Al I partition gives "
                  f"S(298.15 K)={gas['CODATA S298 comparison']['predicted_J_mol_K']:.5f} J/(mol·K); "
                  f"the JANAF Cp RMSE is {gas['CPM']['rmse']:.3f} J/(mol·K). "
                  f"The extrapolated 1-bar liquid–gas crossing is {boiling_result}, "
                  f"versus the JANAF evaluation at {boiling['JANAF_coexistence_K']:.3f} K."),
        paragraph("The published gap better reconciles the enthalpy data. Pinning fusion worsens the drop "
                  "residuals, and tuning the gap to Schmidt Cp worsens the within-liquid slope, which cancels "
                  "all offsets. The next discriminating evidence is independent liquid calorimetry covering "
                  "the upper McDonald range; test any revised shape against Schmidt Cp, the fusion anchor, "
                  "and the same whole-source Leitner holdout. Independent vapor-pressure measurements with "
                  "identified species are needed before accepting the boiling extrapolation."),
        "<h2>Equations and fitted quantities</h2>",
        paragraph("T is in K, P and p° are in Pa, G and H are in J/mol Al, and S and Cp are in J/(mol Al·K). "
                  "For every phase G=H−TS, S=−dG/dT and Cp=dH/dT at fixed pressure. "
                  "The condensed models use the near-ambient path without a pressure correction; Leitner is "
                  "shown at the reported 230000 Pa with its nominal room-temperature FCC zero. "
                  "Each affine energy term h₀−Ts₀ adds h₀ to H and s₀ to S without changing Cp."),
        paragraph(CV_DILATION_EQUATIONS + " " + INPUT_EQUATION),
        paragraph("FCC: H(T)=∫[298.15,T] Cp(u)du, S(T)=S_CODATA(298.15)+∫[298.15,T] Cp(u)/u du. "
                  "Both integrals use 12-point Gauss–Legendre quadrature split at input knots. "
                  "The parent is never evaluated below 7.152 K or above 933.25 K; hold its terminal Cp "
                  "fixed over the final 0.223 K solely to impose the ITS-90 crossing at 933.473 K. "
                  "The imposed S is the 1-bar CODATA value; no pressure or third-law adjustment is inferred. "
                  "Ditmars and McDonald solid drops retain their own FCC zeros."),
        paragraph("Liquid: G₀=3Rθ_E/2+3RT ln[1−exp(−θ_E/T)]−γT²/2−RT ln[1+exp(−ΔG_d/(RT))]. "
                  "ΔG_d=A−BT+CT ln(T/1 K), x=1/[1+exp(ΔG_d/RT)], ΔH_d=A−CT. "
                  "With u=θ_E/T, H₀=3Rθ_E/2+3Rθ_E/(exp(u)−1)+γT²/2+xΔH_d and "
                  "Cp=3Ru² exp(−u)/(1−exp(−u))²+γT−Cx+x(1−x)(ΔH_d)²/(RT²). "
                  "θ_E is in K, γ in J/(mol Al·K²), A in J/mol Al, B and C in J/(mol Al·K). "
                  "Only h₀ and s₀ in G_liquid=G₀+h₀−Ts₀ are calibrated. "
                  "θ_E, γ, B, C are identical across cases; the Cp-tuned case uses the earlier saved A. "
                  "The published He h₀,s₀ are omitted. Review the shape on 933.25–1647.2 K, "
                  "with direct liquid Cp coverage through 1300 K."),
        paragraph("Exact constraint: G_liquid(T_m)=G_FCC(T_m); solve for s₀ given h₀. "
                  "For each weighted case, minimize Q = "
                  f"mean[(r_McDonald/{summary['drop_scale_J_mol']:g} J mol⁻¹)²] + "
                  f"(r_fusion/{summary['fusion_scale_J_mol']:g} J mol⁻¹)² in h₀ by its closed-form weighted mean. "
                  "The row residuals "
                  "are predicted minus observed FCC-referenced enthalpy; fusion is the same-temperature phase "
                  "difference at Schmidt’s 933.25 K. McDonald has one source-block weight with equal row "
                  "weights, using a review scale of 200 J/mol (no row uncertainties were reported). The fusion "
                  f"scale is Schmidt’s reported ±{summary['fusion_scale_J_mol']:g} J/mol. "
                  "This is not a statistical uncertainty model. "
                  "The fusion-pinned control instead imposes fusion exactly and does not minimize Q. "
                  "Within-liquid slopes reuse the McDonald drops only as a diagnostic; no double counting."),
        paragraph("Gas: Z=Σ(2J_i+1)exp(−θ_i/T), θ_i=100hc·wavenumber_i/k_B in K. "
                  "G_gas=h_g−RT ln[(2πmk_BT/h²)^(3/2)(k_BT/p°) Z]+RT ln(P/p°), p°=100000 Pa. "
                  "Here m is the mass in kg of one Al atom, h is Planck’s constant, c is light speed "
                  "in m/s, k_B is Boltzmann’s constant, J_i is the electronic angular momentum and "
                  "wavenumber is per cm. H_gas=h_g+RT[5/2+mean(θ_i/T)], "
                  "Cp=R[5/2+var(θ_i/T)], with moments over the electronic weights. "
                  "The 114 bound levels and mass are fixed with no nuclear-spin factor. Set h_g directly "
                  "from the single CODATA atomization anchor; no free gas entropy term. "
                  "JANAF Al-005 is an evaluated check at 1 bar over 100–6000 K, excluding T=0. "
                  "At boiling the liquid is extrapolated above 1647.2 K; JANAF Al-001 supplies one evaluated "
                  "comparison, not independent vapor-pressure validation. P in the gas expression is "
                  "the atomic partial pressure; the model has no molecular gas species."),
        paragraph(BIGDELI_EQUATIONS + " For comparisons of G and H, subtract only H_Bigdeli(298.15 K) "
                  "from both; entropy is unshifted. The comparison ends at the last FCC calorimetry point "
                  "and does not compare the artificial 0.223 K bridge."),
        "<h2>Observations and benchmarks</h2>",
        paragraph("Liquid and FCC residual points use the corresponding model colors and are also recorded "
                  "observation by observation in the CSV files."),
    ]
    for name in ("liquid.png", "fcc.png", "gas.png"):
        encoded = b64encode((out / name).read_bytes()).decode("ascii")
        parts.append(f'<img alt="{name}" src="data:image/png;base64,{encoded}">')
    parts.append("<details><summary>Coefficients, metrics, comparison limits and source hashes</summary>"
                 f"<pre>{escape(json.dumps(summary, indent=2))}</pre></details></html>")
    (out / "report.html").write_text("\n".join(parts) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("datasets", "dilation-parent", "cp-parent", "output-dir"):
        parser.add_argument(f"--{argument}", required=True, type=Path)
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir()
    marker = out / ".incomplete"
    marker.touch()
    files = copy_inputs(out, args.datasets, args.dilation_parent, args.cp_parent)
    records = {p.relative_to("inputs"): json.loads(raw) for p, (_, raw) in files.items() if p.parts[0] == "inputs"}
    melting, fcc, shapes, gas, rows, coefficients = inputs_and_models(out, records)
    models, liquid, datasets = score_liquid(records, out, melting, fcc, shapes)
    fcc_scores, gas_scores = score_fcc_and_gas(out, records, rows, fcc, gas)
    sanity = []
    for name, model, check_t in (
        ("FCC", fcc, (7.2, 35., 299., 320.1, 700., 933.4)),
        *((label, model, (933.5, 1000., 1600.)) for label, model in models.items()),
        ("GAS", gas, (100., T_REF, 1000., 2700., 5999.)),
    ):
        sanity.extend((name, *values) for values in check_thermal_identities(model, check_t))
    for index, name in ((1, "H"), (2, "S")):
        for t in (LOW, 273.15, 918., melting):
            low, high = sorted((T_REF, t))
            knots = fcc.keywords["knots"]
            integrated = quad(lambda u: fcc.keywords["cp"](u) / (1 if index == 1 else u), T_REF, t,
                              points=knots[(low < knots) & (knots < high)], epsabs=1e-9)[0]
            anchor = fcc(T_REF)[index]
            np.testing.assert_allclose(fcc(t)[index]-anchor, integrated, rtol=0, atol=2e-8)
            sanity.append((f"FCC {name} quadrature", t, fcc(t)[index]-anchor-integrated, "", "", ""))
    write_csv(out / "thermodynamic-checks.csv",
              ("model", "T_K", "G_identity_or_quadrature_error", "dG_dT_plus_S", "dH_dT_minus_Cp", "T_dS_dT_minus_Cp"),
              sanity)
    t_cp = np.array([t for t, _, _ in rows])
    bigdeli = property_grids(out, records, t_cp, melting, fcc, models, gas)
    figures(out, records, rows, datasets, fcc, models, gas)
    summary = {
        "status": "detached unapproved Gibbs fit", "R_J_mol_K": R,
        "melting_ITS90_K": melting, "melting_pressure_Pa": 101325, "drop_scale_J_mol": DROP_SCALE,
        "fusion_scale_J_mol": records[FUSION]["source"]["reported_plus_minus_J_per_mol_Al"],
        "coefficients": coefficients, "liquid_cases": liquid,
        "FCC": fcc_scores, "gas_1bar": gas_scores, "bigdeli": bigdeli,
        "boiling_extrapolation": boiling_check(records, models[PUBLISHED], gas),
        "source_sha256": {p.relative_to("inputs").as_posix(): digest(raw)
                          for p, (_, raw) in files.items() if p.parts[0] == "inputs"},
        "parent_manifests_sha256": {p.as_posix(): digest(raw) for p, (_, raw) in files.items() if p.name == "manifest.json"},
        "versions": {name: version(name) for name in ("numpy", "scipy", "matplotlib")},
    }
    write_json(out / "summary.json", summary)
    report(out, summary)
    for path, (origin, raw) in files.items():
        if origin.read_bytes() != raw or (out / path).read_bytes() != raw:
            raise ValueError(f"Input changed during review: {path}")
    write_json(out / "manifest.json", {"status": summary["status"], "files": {
        p.relative_to(out).as_posix(): digest(p.read_bytes()) for p in sorted(out.rglob("*")) if p.is_file() and p != marker
    }})
    marker.unlink()
    verify_manifest(out)
    print(f"Al joint Gibbs fit at {melting:g} K: "
          f"McDonald liquid RMSE {liquid[PUBLISHED]['metrics']['McDonald liquid']['rmse']:.1f} J/mol, "
          f"fusion residual {liquid[PUBLISHED]['fusion_residual_J_mol']:+.1f} J/mol")


if __name__ == "__main__":
    main()
