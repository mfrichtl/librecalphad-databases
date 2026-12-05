"""Run a matched detached BCC/FCC Fe vacancy refit and write its review evidence."""

import argparse
import csv
from dataclasses import asdict, dataclass
from hashlib import sha256
from importlib.metadata import version
from itertools import product
import json
import math
from pathlib import Path
from shutil import copyfile

import numpy as np
from espei.datasets import check_dataset
from espei.error_functions.non_equilibrium_thermochemical_error import (
    compute_fixed_configuration_property_differences,
    get_prop_samples,
)
from espei.error_functions.residual_base import residual_function_registry
from espei.optimizers.opt_mcmc import EmceeOptimizer
from espei.utils import PickleableTinyDB
from pycalphad import Database, Model, Workspace, variables as v
from pycalphad.codegen.phase_record_factory import PhaseRecordFactory
from pycalphad.core.utils import unpack_species
from scipy.optimize import brentq, least_squares
from symengine import And, Lambdify, Piecewise, S, Symbol
from tinydb import where
from tinydb.storages import MemoryStorage

from libreCalphad.fitting import fit_heat_capacity_candidate, save_candidate
from librecalphad_databases.endmember_implementation import _copy_database


BCC, FCC, LIQUID = PHASES = ("BCC_A2", "FCC_A1", "LIQUID")
SOLIDS = PHASES[:2]
COMPONENTS = ["FE", "VA"]
R, P, TREF, TUNIT, PIVOT = float(v.R), 100000, 298.15, 1500.0, 1400.0
PROPS = ("GM", "HM", "SM", "CPM")
NAMES = ("VBCCCP", "VFCCCP", "VFCCG", "VFCCS")
SCALES = np.array([1., 1., 100., 1.])
LIMITS = np.array([12., 12., 15., 3.])
LIQUID_H = "VLIQH"
MELT_NAMES = (*NAMES, LIQUID_H)
MELT_SCALES = np.append(SCALES, 1000.)
MELT_LIMITS = np.append(LIMITS, 5.)
ENTROPIES = (0., 1.5, 3.)
COEXISTENCE = ((BCC, FCC, 1100, 1300), (FCC, BCC, 1500, 1750), (BCC, LIQUID, 1667, 1900))
CAPACITY_FILES = (
    (BCC, "Rogez1980-table-I", "Rogez–Le Coze", "alpha"),
    (FCC, "Rogez1980-table-I", "Rogez–Le Coze", "gamma"),
    (BCC, "Cezairliyan1974", "Cezairliyan–McClure", "delta"),
    (FCC, "Cezairliyan1974-specimen1", "Cezairliyan–McClure", "gamma"),
    (FCC, "Cezairliyan1974-specimen2", "Cezairliyan–McClure", "gamma"),
    (BCC, "Braun1965", "Braun–Kohlhaas (archival)", "alpha/delta"),
    (FCC, "Braun1965", "Braun–Kohlhaas (archival)", "gamma"),
)
FOLDS = {
    "braun-holdout": "Cezairliyan–McClure",
    "cezairliyan-holdout": "Braun–Kohlhaas (archival)",
}
MORRIS_SOURCE = "Morris et al. (1966)"
MORRIS_DROP = "Morris Table 2 drop"
FERRIER_SOURCE = "Ferrier–Olette (1962)"
FERRIER_DROP = "Ferrier–Olette figure drop"
FERRIER_EXCLUDED = "author-excluded liquid drop"
FERRIER_REDUCTION = "same-source transition reduction"
FERRIER_PRESSURE = 2666.45
VOLLMER_SOURCE = "Vollmer–Kohlhaas–Braun"
SCHAEFERS_SOURCE = "Schaefers et al. (1995)"
SCHAEFERS_DROP = "independent levitation drop comparison"
DESAI_T = "FE-EVALUATED_TRANSFORMATION_T-FCC_A1-BCC_A2-Desai1986-section-2-1.json"
DESAI_HEAT = "FE-DH-FCC_A1-BCC_A2-Desai1986-table-2.json"
SALE_HEAT = "FE-DH-FCC_A1-BCC_A2-SaleNormanton1972-as-quoted-by-Desai1986.json"
BRAUN_PRIMARY = "FE-DH-FCC_A1-BCC_A2-Braun1965-section-1-1.json"
DESAI_SELECTIONS = {"parent": None, "temperature-only": None,
                    "evaluated": DESAI_HEAT, "quoted-heat": SALE_HEAT}
MELT_REVIEW_ARMS = ("melt-vacancy-free", "melt-central", "melt-bcc-fixed", "melt-bcc-fixed-vacancy-free")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class InputRecords:
    def __init__(self, dataset_root, snapshot):
        self.dataset_root = dataset_root
        self.snapshot = snapshot
        self.files = {}

    def read(self, filename, *, disabled=False):
        source, = self.dataset_root.rglob(filename)
        data = json.loads(source.read_text())
        check_dataset(data)
        if data.get("disabled", False) != disabled:
            raise ValueError(f"Unexpected disabled flag: {filename}")
        relative = source.relative_to(self.dataset_root).as_posix()
        destination = self.snapshot / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        copyfile(source, destination)
        self.files[filename] = {"path_from_unary_Fe": relative, "sha256": digest(source)}
        return data


@dataclass(frozen=True)
class Observation:
    file: str
    index: int
    source: str
    branch: str
    property: str
    final: str
    initial: str | None
    temperature_K: float
    observed: float
    dataset_weight: float
    scale: float
    role: str
    reference_temperature_K: float | None = None
    pressure_Pa: float | None = None
    method: str | None = None

    def terms(self):
        t = self.temperature_K
        yield (self.final, t, self.property), 1
        if self.initial:
            yield (self.initial, t, self.property), -1
        elif self.property == "HM":
            reference_t = TREF if self.reference_temperature_K is None else self.reference_temperature_K
            yield (BCC, reference_t, "HM"), -1


def series(files, filename, source, branch, prop, final, *, initial=None,
           scale, role, select=lambda t: True, disabled=False):
    data = files.read(filename, disabled=disabled)
    reference_t, pressure = None, None
    temperatures = np.atleast_1d(data["conditions"]["T"])
    methods = [None] * len(temperatures)
    if role in (MORRIS_DROP, SCHAEFERS_DROP, FERRIER_DROP, FERRIER_EXCLUDED):
        metadata = data["source"]
        if role in (FERRIER_DROP, FERRIER_EXCLUDED):
            output, citation, pressure, reference_t = "DH", "FerrierOlette1962Iron", FERRIER_PRESSURE, TREF
            methods = metadata["series_by_row"]
            if set(methods) - {"A", "B"}:
                raise ValueError(f"Unexpected calorimetry method: {filename}")
        else:
            output, citation = (("DH", "MorrisFoersterSchultzZellars1966") if role == MORRIS_DROP
                                else ("HM", "Schaefers_1995_Enthalp-measure-underco"))
            reference_t = 298.
        if (data["phases"] != [final] or data["output"] != output or data["bibtex"] != citation
                or metadata["reference_phase"] != BCC or metadata["reference_temperature_K"] != reference_t
                or data["conditions"]["P"] != (pressure or 101325)
                or not metadata["basis"].endswith(", J/mol Fe")):
            raise ValueError(f"Unexpected phase, pressure, units or enthalpy reference: {filename}")
    elif role == FERRIER_REDUCTION:
        pressure = FERRIER_PRESSURE
        if (data["phases"] != [initial, final] or data["output"] != f"DH-{initial}-{final}"
                or data["bibtex"] != "FerrierOlette1962Iron" or data["conditions"]["P"] != pressure
                or not data["source"]["basis"].endswith(", J/mol Fe")):
            raise ValueError(f"Unexpected transition convention: {filename}")
    values = np.asarray(data["values"]).ravel()
    weights = np.broadcast_to(data.get("weight", 1), values.shape)
    rows = []
    for index, (t, value, weight, method) in enumerate(zip(temperatures, values, weights, methods, strict=True), 1):
        if not select(t):
            continue
        label = ("alpha" if t < 1500 else "delta") if branch == "alpha/delta" else branch
        row_role = role
        if source == "Rogez–Le Coze" and prop == "CPM" and t == 1041:
            row_role = "Curie peak comparison"
        elif source == "Braun–Kohlhaas (archival)" and branch == "alpha/delta" and label == "alpha":
            row_role = "archival alpha comparison"
        rows.append(Observation(filename, index, source, label, prop, final, initial,
                                float(t), float(value), float(weight), scale, row_role, reference_t,
                                pressure, method))
    return rows


def morris_observations(files):
    rows = []
    for phase, branch in ((BCC, "delta"), (LIQUID, "liquid")):
        rows += series(files, f"FE-DH-{phase}-Morris1966-table-2.json", MORRIS_SOURCE,
                       branch, "HM", phase, scale=500, role=MORRIS_DROP)
    rows += series(files, "FE-DH-BCC_A2-LIQUID-Morris1966-table-3.json", MORRIS_SOURCE,
                   "delta–liquid", "HM", LIQUID, initial=BCC, scale=500,
                   role="same-source fusion reduction", disabled=True)
    return rows


def ferrier_observations(files):
    rows = []
    for phase, branch in ((BCC, "delta"), (LIQUID, "liquid")):
        rows += series(files, f"FE-DH-{phase}-FerrierOlette1962-figure.json",
                       FERRIER_SOURCE, branch, "HM", phase, scale=500, role=FERRIER_DROP)
    rows += series(files, "FE-DH-LIQUID-FerrierOlette1962-excluded-1937C.json",
                   FERRIER_SOURCE, "liquid", "HM", LIQUID, scale=500, role=FERRIER_EXCLUDED, disabled=True)
    for initial, final, branch, label in (
        (FCC, BCC, "gamma–delta", "A4"), (BCC, LIQUID, "delta–liquid", "fusion"),
    ):
        rows += series(files, f"FE-DH-{initial}-{final}-FerrierOlette1962-{label}.json",
                       FERRIER_SOURCE, branch, "HM", final, initial=initial,
                       scale=500, role=FERRIER_REDUCTION, disabled=True)
    return rows


def vollmer_comparisons(files):
    return [
        *series(files, "FE-DH-BCC_A2-LIQUID-Vollmer1966-table-1.json", VOLLMER_SOURCE,
                "delta–liquid", "HM", LIQUID, initial=BCC, scale=500,
                role="fusion comparison", disabled=True),
        *series(files, "FE-CPM-LIQUID-Vollmer1966-table-2.json", VOLLMER_SOURCE,
                "liquid", "CPM", LIQUID, scale=1.2, role="liquid Cp plateau comparison"),
    ]


def observations(files, *, include_morris=False):
    rows = []
    for phase, label, source, branch in CAPACITY_FILES:
        rows += series(files, f"FE-CPM-{phase}-{label}.json", source, branch, "CPM", phase,
                       scale=1.2, role="source split")
    rows += series(files, "FE-DH-BCC_A2-FCC_A1-Rogez1980-section-6-2.json", "Rogez–Le Coze",
                   "alpha–gamma", "HM", FCC, initial=BCC, scale=80, role="training")
    for initial, final, branch in ((BCC, FCC, "alpha–gamma"), (FCC, BCC, "gamma–delta"),
                                   (BCC, LIQUID, "delta–liquid")):
        rows += series(files, f"FE-DH-{initial}-{final}-Braun1965.json",
                       "Braun–Kohlhaas (archival)", branch, "HM", final, initial=initial,
                       scale=80 if final != LIQUID else 500, role="archival transition comparison")
    drop_rows = series(files, "FE-HM-FCC_A1-Anderson1962.json", "Anderson–Hultgren (archival)",
                       "gamma", "HM", FCC, scale=500, role="archival drop comparison")
    rows.extend(drop_rows[:8])
    for phase, prop, branch, lo, hi in ((BCC, "DH", "delta", 1665, 1809), (FCC, "HM", "gamma", 1184, 1665)):
        rows += series(files, f"FE-{prop}-{phase}-Orr1967.json", "Orr–Chipman (evaluated)",
                       branch, "HM", phase, scale=500, role="related evaluation",
                       select=lambda t: lo <= t <= hi)
    fixed_file = "FE-ZPF-BCC_A2-FCC_A1-LIQUID-Benz1961-fixed-points.json"
    fixed = files.read(fixed_file, disabled=True)["conditions"]["T"]
    for index, branch, (initial, final, _, _) in zip((3, 2, 1), ("alpha–gamma", "gamma–delta", "delta–liquid"),
                                                    COEXISTENCE, strict=True):
        rows.append(Observation(fixed_file, index, "Benz–Elliott (selected fixed points)", branch, "GM",
                                final, initial, fixed[index - 1], 0., 1., 3.,
                                "coexistence anchor" if index > 1 else "melting check"))
    if include_morris:
        rows.extend(morris_observations(files))
    return rows, list(reversed(fixed))


def is_training(row, hot_source, *, train_morris=False, train_ferrier=False):
    return (row.role in ("training", "coexistence anchor") or
            row.role == MORRIS_DROP and train_morris or
            row.role == FERRIER_DROP and train_ferrier or
            row.role == "source split" and row.source in ("Rogez–Le Coze", hot_source))


def desai_observations(files):
    adopted = files.read(DESAI_T, disabled=True)
    t, = adopted["conditions"]["T"]
    pressure = adopted["conditions"]["P"]
    if (adopted["output"] != "EVALUATED_TRANSFORMATION_T" or adopted["phases"] != [FCC, BCC]
            or adopted["bibtex"] != "Desai1986" or adopted["values"] != [[[t]]]
            or adopted["conditions"]["X_FE"] != [1.0] or "IPTS-68" not in adopted["source"]["basis"]):
        raise ValueError("Unexpected Desai temperature convention")
    rows = [Observation(DESAI_T, 1, "Desai (1986), adopted temperature", "gamma–delta", "GM",
                        BCC, FCC, t, 0., 1., 3., "alternative coexistence anchor", pressure_Pa=pressure)]
    for filename, source, citation, role in (
        (DESAI_HEAT, "Desai (1986), evaluated heat", "Desai1986", "evaluated transition heat"),
        (SALE_HEAT, "Sale–Normanton as quoted by Desai", "Desai1986", "quoted transition heat"),
        (BRAUN_PRIMARY, "Braun–Kohlhaas (primary heat)", "braun_1965_spezifi-warme-von",
         "shared-source transition comparison"),
    ):
        data = files.read(filename, disabled=True)
        temperature, = data["conditions"]["T"]
        if (data["phases"] != [BCC, FCC] or data["output"] != "DH-FCC_A1-BCC_A2"
                or data["bibtex"] != citation or data["conditions"]["P"] != pressure
                or "J/mol Fe" not in data["source"]["basis"] or (citation == "Desai1986" and temperature != t)):
            raise ValueError(f"Unexpected transition heat convention: {filename}")
        rows.append(Observation(filename, 1, source, "gamma–delta", "HM", BCC, FCC,
                                temperature, float(np.asarray(data["values"]).item()),
                                float(data.get("weight", 1)), 80., role, pressure_Pa=pressure))
    return rows


def joint_training(row, hot_source, train_morris, train_ferrier, selection):
    if selection != "parent" and row.branch == "gamma–delta":
        if row.role == "coexistence anchor":
            return False
        if row.file in (DESAI_T, DESAI_SELECTIONS[selection]):
            return True
    return is_training(row, hot_source, train_morris=train_morris, train_ferrier=train_ferrier)


def occupied_expression(database, phase):
    model = Model(database, COMPONENTS, phase)
    expression = model.GM.xreplace(dict.fromkeys(model.site_fractions, 1))
    if expression.free_symbols != {v.T}:
        raise ValueError(f"{phase}: expected an occupied unary Gibbs function of T only")
    return expression


def compile_thermo(expression, variables=(v.T,)):
    entropy = -expression.diff(v.T)
    return Lambdify(list(variables), [expression, expression + v.T * entropy,
                                     entropy, v.T * entropy.diff(v.T)], backend="llvm")


def corrected_host(base, coefficients, liquid_offset=0):
    bcc_cp, fcc_cp, fcc_g, fcc_s = np.asarray(coefficients) * SCALES
    cp_basis = -(v.T - TREF)**2 / (2 * TUNIT)
    return {BCC: base[BCC] + bcc_cp * cp_basis,
            FCC: base[FCC] + fcc_cp * cp_basis + fcc_g - fcc_s * (v.T - PIVOT),
            LIQUID: base[LIQUID] + liquid_offset}


def host_response(phase, temperature, prop):
    """Linear host increment in scaled optimizer coordinates."""
    t = temperature
    result = np.zeros(len(NAMES))
    shape = {"GM": -(t - TREF)**2 / (2 * TUNIT), "HM": (t*t - TREF*TREF) / (2 * TUNIT),
             "CPM": t / TUNIT}
    if phase in SOLIDS:
        result[SOLIDS.index(phase)] = shape[prop]
    if phase == FCC:
        result[2:] = {"GM": (1, PIVOT - t), "HM": (1, PIVOT), "CPM": (0, 0)}[prop]
    return result * SCALES


@dataclass(frozen=True)
class MeltConstraint:
    temperature: float
    # Relaxed δ minus seed liquid G at the imposed T, before the BCC slope correction.
    delta_minus_liquid: float

    def increments(self, rows, matrix):
        """Add the derived entropy response and the independent liquid H column."""
        liquid_response = np.zeros((len(rows), 2))
        for index, row in enumerate(rows):
            for (phase, t, prop), sign in row.terms():
                if phase == LIQUID:
                    constant, enthalpy = {"GM": (t / self.temperature, 1 - t / self.temperature),
                                          "HM": (0., 1.), "CPM": (0., 0.)}[prop]
                    liquid_response[index] += [sign * constant, sign * enthalpy]
        constant, enthalpy = liquid_response.T
        constrained = np.column_stack((matrix, MELT_SCALES[-1] * enthalpy))
        constrained[:, 0] += constant * host_response(BCC, self.temperature, "GM")[0]
        return self.delta_minus_liquid * constant, constrained

    def offsets(self, coefficients):
        delta_h = float(MELT_SCALES[-1] * coefficients[-1])
        delta_g = self.delta_minus_liquid + host_response(BCC, self.temperature, "GM") @ coefficients[:-1]
        return delta_h, float((delta_h - delta_g) / self.temperature)


def native_nodes(seed, expressions, nodes, *, pressure=P):
    """ESPEI fixed-configuration scorer for the occupied contribution."""
    evaluated = {}
    for phase, prop in sorted({(phase, prop) for phase, _, prop in nodes}):
        temperatures = sorted(t for name, t, output in nodes if (name, output) == (phase, prop))
        model = Model(seed, COMPONENTS, phase)
        sites = [[species.name] for species in model.site_fractions]
        config = [site[0] for site in sites]
        data = {"conditions": {"T": temperatures, "P": pressure}, "values": np.zeros((1, len(temperatures), 1)),
                "solver": {"sublattice_configurations": [config]}, "reference": "occupied evaluation nodes"}
        calculation = get_prop_samples([data], sites)
        statevars = {getattr(v, name): calculation[name] for name in ("N", "P", "T")}
        species = sorted(unpack_species(seed, COMPONENTS), key=str)
        models = {phase: model}
        phase_records = PhaseRecordFactory(seed, species, statevars, models)
        differences = compute_fixed_configuration_property_differences(
            seed, {"species": species, "phase_name": phase, "model": models, "output": prop,
                   "phase_record_factory": phase_records, "calculate_dict": calculation,
                   "str_statevar_dict": {str(key): value for key, value in statevars.items()},
                   "constituents": sites}, parameters={},
        )
        reference = compile_thermo(expressions[phase])(temperatures).reshape(-1, len(PROPS))[:, PROPS.index(prop)]
        np.testing.assert_allclose(differences, reference, atol=1e-7, rtol=1e-11)
        evaluated.update({(phase, t, prop): float(value) for t, value in zip(temperatures, differences, strict=True)})
    return evaluated


@dataclass(frozen=True)
class Vacancy:
    enthalpy: float
    entropy_over_R: float
    magnetic_enthalpy_gap: float = 0.
    curie_K: float = 0.
    empty_constant: float = 250000.
    empty_slope: float = 0.

    def formation(self):
        g = self.enthalpy - self.entropy_over_R * R * v.T
        if self.curie_K:
            return Piecewise((g + self.magnetic_enthalpy_gap * (1 - v.T / self.curie_K)**3,
                              v.T < self.curie_K), (g, True))
        return g


def vacancy_state(temperature, model, formation):
    """Return global minimum and its relaxed G/H/S/Cp correction per mole Fe."""
    t = temperature
    rt = R * t
    empty = model.empty_constant + model.empty_slope * t
    gf, gf_t, gf_tt = formation(t)
    interaction = gf - empty
    slope = gf_t - model.empty_slope

    def stationary(logx):
        return empty + (1 - math.exp(logx))**2 * interaction + rt * logx

    low = -1 - (empty + abs(interaction)) / rt
    boundaries = [low, 0.]
    # N′ can change sign for the separately tested A = 2T convention.
    if interaction > 2 * rt:
        separation = math.sqrt(1 - 2 * rt / interaction)
        boundaries[1:1] = [math.log((1 - separation) / 2), math.log((1 + separation) / 2)]
    minima = []
    for left, right in zip(boundaries[:-1], boundaries[1:], strict=True):
        if stationary(left) < 0 < stationary(right):
            logx = brentq(stationary, left, right, xtol=1e-13)
            x = math.exp(logx)
            y = 1 - x
            mix = math.log1p(-x) + x * logx / y
            h = model.empty_constant * x / y + x * (interaction - t * slope)
            s = -model.empty_slope * x / y - x * slope - R * mix
            gtx = (model.empty_slope + R * logx) / y**2 + slope
            gxx = (rt / x - 2 * y * interaction) / y**2
            cp = -t * x * gf_tt + t * gtx**2 / gxx
            minima.append((x, np.array([h - t * s, h, s, cp])))
    if not minima:
        raise ValueError(f"No vacancy minimum at {t:g} K")
    return min(minima, key=lambda state: state[1][0])


def vacancy_thermo(models):
    thermo = {}
    for phase, model in models.items():
        g = model.formation()
        compiled = Lambdify([v.T], [g, g.diff(v.T), g.diff(v.T, 2)], backend="llvm")
        thermo[phase] = lambda t, model=model, compiled=compiled: vacancy_state(t, model, compiled)
    return thermo


def correction_vector(thermo, rows):
    nodes = {node for row in rows for node, _ in row.terms()}
    corrections = {(phase, t): thermo[phase](t)[1] for phase, t, _ in nodes if phase in thermo}
    zero = np.zeros(len(PROPS))
    return np.array([sum(sign * corrections.get((phase, t), zero)[PROPS.index(prop)]
                         for (phase, t, prop), sign in row.terms()) for row in rows])


def prefit_cp(rows, expressions, hot_source, output):
    coefficients = []
    for phase in SOLIDS:
        cp = -v.T * expressions[phase].diff(v.T, 2)
        selected = [row for row in rows if row.property == "CPM" and row.final == phase
                    and is_training(row, hot_source)]
        records = [{"output": "CPM", "conditions": {"T": [row.temperature_K]},
                    "values": [row.observed], "reference": row.file} for row in selected]
        fit = fit_heat_capacity_candidate(
            records, {"symbolic": {"expression": f"({cp}) + k*T/1500", "k": [0., "fit"]}},
            normalization_basis="J/(mol Fe K)", optimizer_backend="least-squares",
            provenance={"selection": [asdict(row) for row in selected], "stage": "occupied Cp initializer"},
        )
        save_candidate(fit, output / f"prefit-{phase}")
        if fit.outcome != "converged":
            raise ValueError(f"{phase} Cp prefit did not converge")
        coefficients.append(fit.coefficients["symbolic"]["k"])
    return np.array([*coefficients, 0., 0.])


def scales_for(rows, training):
    groups = [(r.source, r.branch, r.property) for r in rows]
    sizes = {group: sum(other == group and fit for other, fit in zip(groups, training, strict=True))
             for group in set(groups)}
    return np.array([r.scale * math.sqrt(max(1, sizes[group])) / r.dataset_weight
                     for r, group in zip(rows, groups, strict=True)])


def fit_parameters(base, matrix, correction, observed, scale, training, start, *,
                   names=NAMES, limits=LIMITS, fixed=()):
    selected = np.array([name not in fixed for name in names])
    jacobian = matrix[training][:, selected] / scale[training, None]
    target = ((base + correction - observed) / scale)[training]
    result = least_squares(lambda x: target + jacobian @ x, start[selected], jac=lambda _: jacobian,
                            bounds=(-limits[selected], limits[selected]), ftol=1e-12, xtol=1e-12, gtol=1e-12)
    singular_values = np.linalg.svd(jacobian, compute_uv=False)
    if not result.success or np.linalg.matrix_rank(jacobian) != selected.sum():
        raise ValueError(f"Joint deterministic fit failed: {result.message}; singular values {singular_values}")
    fitted_names = np.array(names)[selected]
    coefficients = np.zeros(len(names))
    coefficients[selected] = result.x
    evidence = {"status": int(result.status), "message": result.message, "nfev": result.nfev,
                "optimality": result.optimality, "Q": 2 * result.cost,
                "scaled_start": dict(zip(fitted_names, start[selected], strict=True)),
                "jacobian_singular_values": singular_values.tolist(),
                "active_bounds": dict(zip(fitted_names, result.active_mask.tolist(), strict=True))}
    return coefficients, evidence


def sample(seed, center, jacobian, target, prefix, *, names=NAMES, limits=LIMITS):
    """Run ESPEI's ensemble optimizer on the same precomputed residual vector."""
    from scipy.stats import norm

    class MatchedResidual:
        def __init__(self, database, datasets, phase_models, symbols_to_fit, data_weights):
            assert tuple(symbols_to_fit) == names and len(datasets) == 0

        def get_likelihood(self, parameters):
            if np.any(abs(parameters) > limits):
                return -np.inf
            return float(norm.logpdf(target + jacobian @ parameters).sum())

    class CenteredOptimizer(EmceeOptimizer):
        def initialize_new_chains(self, params, chains_per_parameter, std_deviation, deterministic=True):
            _, singular_values, right = np.linalg.svd(jacobian, full_matrices=False)
            transform = right.T / singular_values
            random = np.random.RandomState(48931)
            chains = params + std_deviation * random.normal(size=(32, len(params))) @ transform.T
            chains = np.clip(chains, -0.999 * limits, 0.999 * limits)
            chains[0] = params
            return chains

    database = _copy_database(seed)
    database.symbols.update(dict(zip(names, map(float, center), strict=True)))
    registry = residual_function_registry.get_registered_residual_functions()
    stock = registry[:]
    with PickleableTinyDB(storage=MemoryStorage) as datasets:
        registry[:] = [MatchedResidual]
        try:
            optimizer = CenteredOptimizer(database)
            optimizer.save_interval = 240
            optimizer.fit(names, datasets, iterations=240, chain_std_deviation=0.35,
                          tracefile=str(prefix) + "-walkers.npy",
                          probfile=str(prefix) + "-log-probability.npy")
        finally:
            registry[:] = stock
    chain, logp = optimizer.sampler.chain, optimizer.sampler.lnprobability
    assert chain.shape == (32, 240, len(names)) and np.isfinite(logp).all()
    residuals = target + chain @ jacobian.T
    np.testing.assert_allclose(logp, norm.logpdf(residuals).sum(axis=-1), atol=1e-9)
    retained = chain[:, 80:, :]
    relative_logp = logp[:, 80:]
    index = np.unravel_index(relative_logp.argmax(), relative_logp.shape)
    best = retained[index]
    return best, {"walkers": 32, "steps": 240, "discard": 80, "initial_seed": 48931,
                  "initial_std_in_jacobian_coordinates": 0.35,
                  "highest_retained_logp": float(relative_logp[index]),
                  "Q": float(np.sum((target + jacobian @ best)**2)),
                  "acceptance_fraction": optimizer.sampler.acceptance_fraction.tolist(),
                   "retained_scaled_quantiles_05_50_95": np.quantile(
                       retained.reshape(-1, len(names)), [.05, .5, .95], axis=0).tolist()}


def phases_thermo(host, defects):
    thermo = vacancy_thermo(defects)
    functions = {phase: compile_thermo(expression) for phase, expression in host.items()}

    def evaluate(phase, t):
        occupied = functions[phase](t)
        if phase in thermo:
            x, delta = thermo[phase](t)
            return occupied + delta, x
        return occupied, 0.

    return evaluate


def crossings(evaluate, target):
    roots = []
    for (left, right, lo, hi), observed in zip(COEXISTENCE, target, strict=True):
        difference = lambda t: float(evaluate(right, t)[0][0] - evaluate(left, t)[0][0])
        # Probe both sides of the seed's high-T branch before accepting a root.
        bounds = sorted({lo, hi} | ({math.nextafter(1811., -math.inf), 1811.} if lo < 1811 < hi else set()))
        brackets = [(a, b) for a, b in zip(bounds[:-1], bounds[1:], strict=True)
                    if difference(a) * difference(b) < 0]
        if len(brackets) != 1 or brackets[0][1] - brackets[0][0] < 1e-8:
            raise ValueError(f"{left} → {right}: expected one continuous crossing; got {brackets}")
        t = brentq(difference, *brackets[0], xtol=1e-9)
        assert abs(difference(t)) < 1e-6
        before, after = (evaluate(p, t)[0] for p in (left, right))
        roots.append({"from": left, "to": right, "T_K": t, "selected_reference_K": observed,
                      "error_K": t - observed, "latent_H_J_mol": float(after[1] - before[1])})
    grid = np.linspace(300, 1900, 641)
    winners = [min(PHASES, key=lambda phase: evaluate(phase, float(t))[0][0]) for t in grid]
    expected = np.array([BCC, FCC, BCC, LIQUID])[np.searchsorted([row["T_K"] for row in roots], grid)]
    away_from_ties = np.all(abs(np.subtract.outer(grid, [row["T_K"] for row in roots])) > 1e-7, axis=1)
    np.testing.assert_array_equal(np.array(winners)[away_from_ties], expected[away_from_ties])
    return roots


def branchwise_xml(expression, cuts):
    """Flatten the occupied T branches to XML intervals with no nested conditions."""
    intervals = []
    boundaries = [0., *sorted(cuts), 10000.]
    for lo, hi in zip(boundaries[:-1], boundaries[1:], strict=True):
        sample_t = (lo + hi) / 2
        replacements = {}
        for piece in expression.atoms(Piecewise):
            replacements[piece] = next(term for term, condition in zip(piece.args[::2], piece.args[1::2])
                                       if condition.subs({v.T: sample_t}) == S.true)
        branch = expression.xreplace(replacements)
        assert not branch.atoms(Piecewise)
        intervals.append((branch, And(lo <= v.T, v.T < hi)))
    return Piecewise(*intervals, (0, True))


def fixed_model(database, phase):
    model = Model(database, COMPONENTS, phase)
    site_fractions = model.site_fractions
    if v.Y(phase, 0, "VA") not in site_fractions:
        return compile_thermo(occupied_expression(database, phase))
    return compile_thermo(model.GM.xreplace({v.Y(phase, 1, "VA"): 1}),
                          (v.T, v.Y(phase, 0, "FE"), v.Y(phase, 0, "VA")))


def export_checked(seed, host, defects, cutoffs, evaluate, transitions, path, *, liquid_offset=None):
    database = _copy_database(seed)
    for phase, prefix, sites in ((BCC, "JVBC", (1, 3)), (FCC, "JVFC", (1, 1))):
        current = seed.phases[phase]
        assert tuple(current.sublattices) == sites
        assert [{species.name for species in site} for site in current.constituents] == [{"FE"}, {"VA"}]
        database.phases[phase].model_hints.clear()
        database._parameters.remove(where("phase_name") == phase)
        # Low magnetic branch is inclusive in the native Model.
        host_cut = math.nextafter(cutoffs[phase], math.inf)
        database.symbols[prefix + "OCC"] = branchwise_xml(host[phase], (host_cut, 1811.))
        database.add_parameter("G", phase, (("FE",), ("VA",)), 0, Symbol(prefix + "OCC"))
        if phase in defects:
            model = defects[phase]
            database.add_phase_constituents(phase, [COMPONENTS, ["VA"]])
            empty = model.empty_constant + model.empty_slope * v.T
            cuts = (model.curie_K,) if model.curie_K else ()
            database.symbols[prefix + "VAC"] = branchwise_xml(empty, ())
            database.symbols[prefix + "INT"] = branchwise_xml(model.formation() - empty, cuts)
            database.add_parameter("G", phase, (("VA",), ("VA",)), 0, Symbol(prefix + "VAC"))
            database.add_parameter("G", phase, (("FE", "VA"), ("VA",)), 0, Symbol(prefix + "INT"))
    liquid_g = ((where("phase_name") == LIQUID) & (where("parameter_type") == "G")
                & (where("constituent_array") == ((v.Species("FE"),),))
                & (where("parameter_order") == 0))
    if liquid_offset is not None:
        original, = seed.search(liquid_g)
        assert "JVLIQH" not in database.symbols
        database.symbols["JVLIQH"] = branchwise_xml(liquid_offset, ())
        database._parameters.update({"parameter": original["parameter"] + Symbol("JVLIQH")}, liquid_g)
    database.to_file(str(path), fmt="xml", if_exists="raise")
    loaded = Database(str(path))
    for phase in set(seed.phases) - set(SOLIDS):
        assert seed.phases[phase] == loaded.phases[phase]
        query = where("phase_name") == phase
        if phase == LIQUID and liquid_offset is not None:
            query &= ~liquid_g
            revised, = loaded.search(liquid_g)
            assert revised == {**original, "parameter": original["parameter"] + Symbol("JVLIQH")}
        assert seed.search(query) == loaded.search(query)
    assert seed.refstates == loaded.refstates
    assert all(loaded.symbols[name] == expression for name, expression in seed.symbols.items())
    occupied_error, xml_error, relax_error = (np.zeros(4) for _ in range(3))
    native_eq_checks = []
    reloaded_models = {phase: fixed_model(loaded, phase) for phase in PHASES}
    liquid_error = np.zeros(4)
    if liquid_offset is not None:
        native_liquid = fixed_model(database, LIQUID)
        seed_liquid = fixed_model(seed, LIQUID)
        compiled_liquid = compile_thermo(host[LIQUID])
        for t in (*np.linspace(298, 1900, 65), transitions[2]["T_K"],
                  math.nextafter(1811., -math.inf), 1811., math.nextafter(1811., math.inf)):
            reloaded = reloaded_models[LIQUID](t)
            liquid_error = np.maximum(liquid_error, abs(reloaded - compiled_liquid(t)))
            np.testing.assert_allclose(reloaded, native_liquid(t), atol=1e-7, rtol=0.)
            np.testing.assert_allclose(reloaded[3], seed_liquid(t)[3], atol=1e-9, rtol=0.)
        assert np.all(liquid_error < [1e-4, 1e-4, 1e-7, 1e-7]), liquid_error

    def reloaded_thermo(phase, t):
        fit, x = evaluate(phase, t)
        probe = reloaded_models[phase]
        if phase not in defects:
            return probe(t), 0.
        result = probe([t, 1 - x, x])
        # The native fixed-Y property omits the relaxation derivative.
        result[3] = fit[3]
        return result, x

    for phase in SOLIDS:
        analytic_host = compile_thermo(host[phase])
        native, roundtrip = (fixed_model(db, phase) for db in (database, loaded))
        probes = sorted(set(np.linspace(300, 1900, 65)) |
                        {probe for t in (cutoffs[phase], 1811.) if t >= 300
                         for probe in (math.nextafter(t, -math.inf), t, math.nextafter(t, math.inf))})
        for t in probes:
            if phase not in defects:
                occupied_error = np.maximum(occupied_error, abs(roundtrip(t) - analytic_host(t)))
                xml_error = np.maximum(xml_error, abs(roundtrip(t) - native(t)))
                continue
            model = defects[phase]
            state, x = evaluate(phase, t)
            occupied_error = np.maximum(occupied_error, abs(roundtrip([t, 1., 0.]) - analytic_host(t)))
            for y in (max(1e-12, x), 0.5, 0.99, 0.9999):
                dof = [t, 1 - y, y]
                xml_error = np.maximum(xml_error, abs(roundtrip(dof) - native(dof)))
            if x >= 1e-12:
                relax_error[:3] = np.maximum(relax_error[:3], abs(roundtrip([t, 1 - x, x])[:3] - state[:3]))
            empty = model.empty_constant + model.empty_slope * t
            remaining = 1e-8
            np.testing.assert_allclose(roundtrip([t, remaining, 1 - remaining])[0] * remaining,
                                       empty, rtol=5e-6, atol=0.002)

    for t in (900., 1350., 1750., 1870.,
              (transitions[1]["T_K"] + transitions[2]["T_K"]) / 2):
        phase = min(PHASES, key=lambda name: evaluate(name, t)[0][0])
        workspace = Workspace(database=loaded, components=COMPONENTS, phases=PHASES,
                              conditions={v.N: 1, v.P: P, v.T: t})
        assert {name for name in workspace.eq.Phase.flat if name} == {phase}
        expected, x = evaluate(phase, t)
        actual = float(workspace.eq.GM.item())
        np.testing.assert_allclose(actual, expected[0], atol=1e-5, rtol=0.)
        y = None
        if phase in defects:
            model = Model(loaded, COMPONENTS, phase)
            column = model.site_fractions.index(v.Y(phase, 0, "VA"))
            y = float(workspace.eq.Y.reshape(-1, workspace.eq.Y.shape[-1])[0, column])
            np.testing.assert_allclose(y, x, rtol=0.01, atol=1e-8)
        native_eq_checks.append({"T_K": t, "phase": phase, "G_error_J_mol": actual - expected[0],
                                 "native_vacancy_fraction": y, "expected": x})
    derivative_probe = 0.
    for phase in defects:
        # Cp from dH/dT with an independently re-minimized occupancy at each T.
        temps = (800., 1020., 1100., 1350., 1750., 1840.)
        for t in temps:
            h_minus, h_plus = [evaluate(phase, t + dt)[0][1] for dt in (-0.01, 0.01)]
            error = abs((h_plus - h_minus) / 0.02 - evaluate(phase, t)[0][3])
            derivative_probe = max(derivative_probe, error)
    assert derivative_probe < 1e-5
    native_transition_checks = []
    vacancy_grid = np.geomspace(1e-14, 0.9999, 1401)
    points = np.column_stack((1 - vacancy_grid, vacancy_grid, np.ones(vacancy_grid.size)))
    for root in transitions:
        t, left, right = root["T_K"], root["from"], root["to"]
        actual, default = [], []
        for phase in (left, right):
            workspace = Workspace(database=loaded, components=COMPONENTS, phases=[phase],
                                  conditions={v.N: 1, v.P: P, v.T: t})
            default.append(float(workspace.eq.GM.item()))
            if phase in defects:
                # The default seed can miss sub-ppm minima. Supply a common
                # log-spaced grid independent of the analytic occupancy.
                workspace.calc_opts = {"points": {phase: points}}
            actual.append(float(workspace.eq.GM.item()))
        np.testing.assert_allclose(actual[0], actual[1], atol=2e-5, rtol=0.)
        native_transition_checks.append({"T_K": t, "from": left, "to": right,
                                         "default_G_difference_J_mol": default[1] - default[0],
                                         "dilute_grid_G_difference_J_mol": actual[1] - actual[0]})
    for err in (occupied_error, xml_error, relax_error):
        assert np.all(err < [1e-4, 1e-4, 1e-7, 1e-7]), err
    reloaded_roots = crossings(reloaded_thermo, [root["selected_reference_K"] for root in transitions])
    np.testing.assert_allclose([r["T_K"] for r in reloaded_roots], [r["T_K"] for r in transitions],
                               atol=1e-6, rtol=0.)
    evidence = {
        "occupied_max_G_H_S_Cp": occupied_error.tolist(), "XML_max_G_H_S_Cp": xml_error.tolist(),
        "fixed_occupancy_max_G_H_S_at_relaxation": relax_error[:3].tolist(),
        "relaxed_Cp_max_enthalpy_difference_error": derivative_probe, "equilibrium": native_eq_checks,
        "transition_equilibria": native_transition_checks, "reloaded_crossings": reloaded_roots,
    }
    if liquid_offset is not None:
        evidence["liquid_max_G_H_S_Cp_error"] = liquid_error.tolist()
    return reloaded_thermo, evidence


def load_defect_controls(files, parent, seed_file, expressions, tc):
    bcc_record = files.read("FE-VACANCY_FORMATION_H-BCC_A2-DeSchepper1983-table-III.json", disabled=True)
    pm, fm, alternative = np.asarray(bcc_record["values"]).ravel()
    labels = [row["label"] for row in bcc_record["source"]["rows"]]
    assert labels == ["preferred-paramagnetic", "fully-ordered-limit", "alternative-paramagnetic"]
    fcc_file = "FE-VACANCY_FORMATION_E-FCC_A1-Schaefer1977-table-1-fcc.json"
    fcc_record = files.read(fcc_file, disabled=True)
    gamma = fcc_record["values"][0][0][0]
    manifest = json.loads((parent / "manifest.json").read_text())
    assert digest(seed_file) == manifest["sha256"]["seed.xml"]
    errors, parent_files = {}, {}
    seed_bcc = compile_thermo(expressions[BCC])
    for entropy in ENTROPIES:
        name = f"s{entropy:g}.csv"
        parent_files[name] = digest(parent / name)
        assert parent_files[name] == manifest["sha256"][name]
        thermo = vacancy_thermo({BCC: Vacancy(pm, entropy, fm - pm, tc)})[BCC]
        with (parent / name).open(newline="") as stream:
            trials = list(csv.DictReader(stream))
        actual, expected = [], []
        for row in trials:
            t = float(row["T_K"])
            x, delta = thermo(t)
            actual.append([x, *(seed_bcc(t) + delta)])
            expected.append([float(row[key]) for key in ("y_VA_Fe_site", "relaxed_G_J_mol",
                             "relaxed_H_J_mol", "relaxed_S_J_mol_K", "relaxed_Cp_J_mol_K")])
        np.testing.assert_allclose(actual, expected, atol=2e-8, rtol=1e-11)
        errors[name] = np.max(abs(np.array(actual) - expected), axis=0).tolist()
    benchmarks = {}
    for filename in (
        "FE-VACANCY_FRACTION_ESTIMATE-BCC_A2-Schaefer1977-delta-melting.json",
        "FE-VACANCY_FRACTION_ESTIMATE-BCC_A2-Matter1979-melting-delta.json",
        "FE-VACANCY_FORMATION_E-FCC_A1-Matter1979-table-2-gamma.json",
        "FE-VACANCY_FORMATION_E-FCC_A1-Maier1978-text-gamma.json",
        "FE-VACANCY_FORMATION_S_OVER_KB-BCC_A2-Hatcher1979-calculated.json",
        "FE-VACANCY_MAGNETIC_FORMATION_S_OVER_KB-FCC_A1-Li2021-fig-4c.json",
        "FE-VACANCY_EIM_MAGNETIC_FORMATION_ENTROPY-BCC_A2-Schneider2020-fig-1e-quantum.json",
        "FE-MELTING_ARREST_T-BCC_A2-LIQUID-Cezairliyan1974-figure-2.json",
    ):
        benchmarks[filename] = files.read(filename, disabled=True)
    return pm, fm, gamma, alternative, benchmarks, {"sha256": parent_files, "max_errors": errors}


def review_case(name, fold, rows, compiled, target, coefficients, defects, evidence,
                base, matrix, correction, scale, training, *, melt=None):
    transitions = crossings(compiled, target)
    if melt is not None:
        np.testing.assert_allclose(transitions[2]["T_K"], melt.temperature, atol=1e-7, rtol=0.)
        assert compiled(FCC, melt.temperature)[0][0] > compiled(BCC, melt.temperature)[0][0]
        assert transitions[2]["latent_H_J_mol"] > 0
        transitions[2]["imposed"] = True
    observations = base + matrix @ coefficients + correction
    residuals = observations - np.array([row.observed for row in rows])
    # Cross-check the assembled ESPEI node differences on each returned arm.
    independently = [sum(sign * compiled(phase, t)[0][PROPS.index(prop)]
                         for (phase, t, prop), sign in row.terms()) for row in rows]
    np.testing.assert_allclose(observations, independently, atol=1e-7, rtol=1e-11)
    scores = [{"fold": fold, "case": name, **asdict(row), "training": bool(fit),
               "prediction": prediction, "residual": residual,
               "stable_phase_at_T": min(PHASES, key=lambda p: compiled(p, row.temperature_K)[0][0]),
               "sigma_effective": weight, "Q_term": (residual / weight)**2 if fit else None}
              for row, fit, prediction, residual, weight in zip(
                  rows, training, observations, residuals, scale, strict=True)]
    if melt is not None:
        equality, = [row for row in scores if row["role"] == "melting check"]
        assert not equality["training"] and abs(equality["residual"]) < 1e-7
        equality.update(role="imposed melt equality", stable_phase_at_T=f"{BCC} + {LIQUID}")
    names, scales = (MELT_NAMES, MELT_SCALES) if melt is not None else (NAMES, SCALES)
    return {"name": name, "fold": fold, "coefficients": dict(zip(names, coefficients * scales, strict=True)),
            "defects": {phase: asdict(model) for phase, model in defects.items()}, "optimizer": evidence,
            "Q": float(np.sum((residuals[training] / scale[training])**2)), "transitions": transitions,
            "occupancy_ppm": {phase: {str(t): 1e6 * compiled(phase, t)[1] for t in (1184.15, 1500., 1665.15, 1750., 1800., 1811.)}
                              for phase in SOLIDS}}, scores


def run(args):
    from joint_vacancy_report import write_report

    output = args.output
    output.mkdir()
    marker = output / ".incomplete"
    marker.touch()
    inputs = output / "inputs"
    inputs.mkdir()
    files = InputRecords(args.datasets, inputs / "datasets")
    for path in (args.seed, Path(__file__), Path(__file__).with_name("joint_vacancy_report.py"),
                 Path(__file__).with_name("joint-vacancy-model-selection.md")):
        copyfile(path, inputs / ("seed.xml" if path == args.seed else path.name))
    rows, parent_target = observations(files, include_morris=args.include_morris)
    if args.constrain_melt:
        rows.extend(vollmer_comparisons(files))
        rows.extend(series(files, "FE-HM-LIQUID-Schaefers1994.json", SCHAEFERS_SOURCE,
                           "liquid", "HM", LIQUID, scale=500, role=SCHAEFERS_DROP))
    if args.include_ferrier:
        rows.extend(ferrier_observations(files))
    if args.desai:
        transition_rows = desai_observations(files)
        rows.extend(transition_rows)
    seed = Database(str(args.seed))
    expressions = {phase: occupied_expression(seed, phase) for phase in PHASES}
    cutoffs = {}
    for phase, attribute in ((BCC, "TC"), (FCC, "NT")):
        model = Model(seed, COMPONENTS, phase)
        cutoffs[phase] = float(getattr(model, attribute).xreplace(dict.fromkeys(model.site_fractions, 1.)))
    assert cutoffs[BCC] > 1000 and cutoffs[FCC] > 0
    pm, fm, gamma, alternative, benchmarks, parent = load_defect_controls(
        files, args.control, args.seed, expressions, cutoffs[BCC],
    )
    if args.desai:
        for filename in (
            "FE-TRANSFORMATION_ARREST_T-FCC_A1-BCC_A2-CezairliyanMcClure1973-table-3.json",
            "FE-TRANSFORMATION_RADIANCE_T-FCC_A1-BCC_A2-CezairliyanMcClure1973-table-4.json",
            "FE-MELTING_RADIANCE_T-BCC_A2-LIQUID-CezairliyanMcClure1973-table-4.json",
            "FE-TRANSFORMATION_NORMAL_SPECTRAL_EMITTANCE-FCC_A1-BCC_A2-CezairliyanMcClure1973-table-5.json",
            "FE-MELTING_NORMAL_SPECTRAL_EMITTANCE-BCC_A2-LIQUID-CezairliyanMcClure1973-table-5.json",
            "FE-PULSE_TRANSFORMATION_ENERGY-FCC_A1-BCC_A2-CezairliyanMcClure1973-R-4.json",
        ):
            benchmarks[filename] = files.read(filename, disabled=True)
    control_path = inputs / "control"
    control_path.mkdir()
    for filename in ("manifest.json", *parent["sha256"]):
        copyfile(args.control / filename, control_path / filename)

    nodes_by_pressure = {}
    for row in rows:
        nodes_by_pressure.setdefault(row.pressure_Pa or P, set()).update(node for node, _ in row.terms())
    occupied = {pressure: native_nodes(seed, expressions, nodes, pressure=pressure)
                for pressure, nodes in nodes_by_pressure.items()}
    base = np.array([sum(sign * occupied[row.pressure_Pa or P][node] for node, sign in row.terms())
                     for row in rows])
    matrix = np.array([sum(sign * host_response(*node) for node, sign in row.terms()) for row in rows])
    observed = np.array([row.observed for row in rows])
    zero = np.zeros_like(base)
    cases, all_scores, all_curves, exports, reloaded_curves = [], [], {}, {}, {}
    folds = {fold: (hot_source, args.include_morris, args.include_ferrier) for fold, hot_source in FOLDS.items()}
    if args.include_morris:
        folds.update({f"{fold}-morris-holdout": (hot_source, False, args.include_ferrier)
                      for fold, hot_source in FOLDS.items()})
    if args.include_ferrier:
        folds.update({f"{fold}-ferrier-holdout": (hot_source, True, False) for fold, hot_source in FOLDS.items()})
    scenarios = {
        fold if selection == "parent" else f"{fold}-{selection}": (fold, selection)
        for fold in folds for selection in (DESAI_SELECTIONS if args.desai else ("parent",))
    }
    starts, parent_centers = {}, {}
    for fold, (base_fold, selection) in scenarios.items():
        hot_source, train_morris, train_ferrier = folds[base_fold]
        target = (parent_target if selection == "parent"
                  else [parent_target[0], transition_rows[0].temperature_K, parent_target[-1]])
        destination = output / fold
        destination.mkdir()
        training = np.array([joint_training(row, hot_source, train_morris, train_ferrier, selection)
                             for row in rows])
        fit_liquid_h = any(fit and row.final == LIQUID and row.role in (MORRIS_DROP, FERRIER_DROP)
                           for row, fit in zip(rows, training, strict=True))
        scale = scales_for(rows, training)
        if selection == "parent":
            starts[base_fold] = prefit_cp(rows, expressions, hot_source, destination)
        start = starts[base_fold]

        def solve(correction, *, fix_bcc=False):
            return fit_parameters(base, matrix, correction, observed, scale, training, start,
                                  fixed=(NAMES[0],) if fix_bcc else ())

        def record(name, coefficients, defects, correction, evidence=None, export=False, *,
                   melt=None, response=matrix):
            offset = None
            if melt is None:
                host = corrected_host(expressions, coefficients)
            else:
                delta_h, delta_s = melt.offsets(coefficients)
                offset = delta_h - v.T * delta_s
                host = corrected_host(expressions, coefficients[:-1], offset)
            evaluate = phases_thermo(host, defects)
            case, scores = review_case(name, fold, rows, evaluate, target, coefficients, defects, evidence,
                                        base, response, correction, scale, training, melt=melt)
            if melt is not None:
                case["liquid_offset"] = {"delta_H_J_mol": delta_h, "derived_delta_S_J_mol_K": delta_s,
                                          "H_fitted": fit_liquid_h}
            cases.append(case)
            all_scores.extend(scores)
            all_curves[fold, name] = evaluate
            if export:
                filename = f"{name}.xml"
                reloaded, checks = export_checked(
                    seed, host, defects, cutoffs, evaluate, case["transitions"], destination / filename,
                    liquid_offset=offset,
                )
                reloaded_curves[fold, name], exports[f"{fold}/{filename}"] = reloaded, checks
                for source, key in ((MORRIS_SOURCE, "Morris"), (FERRIER_SOURCE, "Ferrier_Olette")):
                    errors = [
                        sum(sign * reloaded(phase, t)[0][1] for (phase, t, _), sign in row.terms())
                        - score["prediction"]
                        for row, score in zip(rows, scores, strict=True) if row.source == source
                    ]
                    if errors:
                        np.testing.assert_allclose(errors, 0, atol=1e-4, rtol=0.)
                        checks[f"{key}_max_absolute_H_error_J_mol"] = max(map(abs, errors))
                if melt is not None:
                    errors = [reloaded(LIQUID, row.temperature_K)[0][1]
                              - reloaded(BCC, row.reference_temperature_K)[0][1] - score["prediction"]
                              for row, score in zip(rows, scores, strict=True) if row.role == SCHAEFERS_DROP]
                    np.testing.assert_allclose(errors, 0, atol=1e-4, rtol=0.)
                    checks["Schaefers_max_absolute_H_error_J_mol"] = max(map(abs, errors))

        if not args.desai:
            reference, diagnostics = solve(zero)
            record("installed-seed", np.zeros(4), {}, zero)
            record("vacancy-free", reference, {}, zero, diagnostics, export=True)
            restricted, diagnostics = solve(zero, fix_bcc=True)
            record("bcc-fixed-vacancy-free", restricted, {}, zero, diagnostics, export=True)
        for s_bcc, s_fcc in (() if args.desai else product(ENTROPIES, repeat=2)):
            label = f"b{s_bcc:g}-f{s_fcc:g}"
            defects = {BCC: Vacancy(pm, s_bcc, fm - pm, cutoffs[BCC]), FCC: Vacancy(gamma, s_fcc)}
            correction = correction_vector(vacancy_thermo(defects), rows)
            record("fixed-" + label, reference, defects, correction)
            fitted, diagnostics = solve(correction)
            central = s_bcc == s_fcc == 1.5
            record("joint-" + label, fitted, defects, correction, diagnostics, export=central)
            if central:
                restricted, restricted_diagnostics = solve(correction, fix_bcc=True)
                record("bcc-fixed-joint-b1.5-f1.5", restricted, defects, correction,
                       restricted_diagnostics, export=True)
                sampled, sampling = sample(seed, fitted, matrix[training] / scale[training, None],
                                           ((base + correction - observed) / scale)[training],
                                           destination / "joint-b1.5-f1.5")
                record("espei-b1.5-f1.5", sampled, defects, correction, sampling)
                empty = {phase: Vacancy(**{**asdict(model), "empty_constant": 0., "empty_slope": 2.})
                         for phase, model in defects.items()}
                record("empty-2T", fitted, empty, correction_vector(vacancy_thermo(empty), rows),
                       export=fold == "braun-holdout")
                other_gamma = next(data for name, data in benchmarks.items() if "Matter1979-table-2-gamma" in name)
                lower = {BCC: Vacancy(alternative, s_bcc, fm - alternative, cutoffs[BCC]),
                         FCC: Vacancy(other_gamma["values"][0][0][0], s_fcc)}
                lower_correction = correction_vector(vacancy_thermo(lower), rows)
                lower_fit, lower_diagnostics = solve(lower_correction)
                record("alternative-enthalpies", lower_fit, lower, lower_correction, lower_diagnostics)

        if args.constrain_melt:
            central_defects = {BCC: Vacancy(pm, 1.5, fm - pm, cutoffs[BCC]), FCC: Vacancy(gamma, 1.5)}
            t_melt = target[-1]
            occupied_gap = occupied[P][BCC, t_melt, "GM"] - occupied[P][LIQUID, t_melt, "GM"]
            arms = [
                ("melt-vacancy-free", {}, False),
                ("melt-central", central_defects, False),
                ("melt-bcc-fixed", central_defects, True),
            ]
            if args.desai:
                arms.append(("melt-bcc-fixed-vacancy-free", {}, True))
            if selection == "evaluated" and base_fold in FOLDS:
                for s_bcc, s_fcc in product(ENTROPIES, repeat=2):
                    if (s_bcc, s_fcc) != (1.5, 1.5):
                        arms.append((f"melt-b{s_bcc:g}-f{s_fcc:g}", {
                            BCC: Vacancy(pm, s_bcc, fm - pm, cutoffs[BCC]),
                            FCC: Vacancy(gamma, s_fcc),
                        }, False))
            for name, defects, fix_bcc in arms:
                thermo = vacancy_thermo(defects)
                vacancy_g = thermo[BCC](t_melt)[1][0] if BCC in thermo else 0.
                melt = MeltConstraint(t_melt, occupied_gap + vacancy_g)
                increment, response = melt.increments(rows, matrix)
                correction = correction_vector(thermo, rows) + increment
                fixed = [NAMES[0]] if fix_bcc else []
                if not fit_liquid_h:
                    fixed.append(LIQUID_H)
                fitted, diagnostics = fit_parameters(
                    base, response, correction, observed, scale, training, np.append(start, 0.),
                    names=MELT_NAMES, limits=MELT_LIMITS, fixed=fixed,
                )
                export = not args.desai or (name in MELT_REVIEW_ARMS
                                            and (selection == "evaluated" or base_fold in FOLDS))
                record(name, fitted, defects, correction, diagnostics, export=export,
                       melt=melt, response=response)
                if args.desai and name == "melt-vacancy-free":
                    fixed_host = fitted
                if args.desai and name == "melt-central":
                    # Preserve the vacancy-free solid coefficients and liquid H; rederive liquid S.
                    record("melt-fixed-host", fixed_host, defects, correction,
                           export=selection == "evaluated" and base_fold in FOLDS,
                           melt=melt, response=response)
                    if selection == "parent":
                        parent_centers[base_fold] = fitted
                    else:
                        record("melt-parent-rescored", parent_centers[base_fold], defects, correction,
                               melt=melt, response=response)
                sample_selection = (not args.desai or selection == "evaluated"
                                    or selection == "quoted-heat" and base_fold in FOLDS)
                if fit_liquid_h and name == "melt-central" and sample_selection:
                    sampled, sampling = sample(seed, fitted, response[training] / scale[training, None],
                                               ((base + correction - observed) / scale)[training],
                                               destination / name, names=MELT_NAMES, limits=MELT_LIMITS)
                    record("melt-espei", sampled, defects, correction, sampling, export=True,
                           melt=melt, response=response)

    write_csv(output / "residuals.csv", all_scores)
    results = {"cases": cases, "control_parity": parent, "XML_checks": exports,
               "source_files": files.files, "seed_sha256": digest(args.seed),
               "temperature_K": [298. if args.include_morris else TREF, 1900],
               "folds": {fold: {"hot_cp_training_source": source, "train_morris": morris, "train_ferrier": ferrier}
                         for fold, (source, morris, ferrier) in folds.items()},
               "includes_ferrier": args.include_ferrier,
               "pressure_Pa": P, "scales": dict(zip(NAMES, SCALES, strict=True)),
               "scaled_bounds_abs": dict(zip(NAMES, LIMITS, strict=True)),
               "software": {package: version(package) for package in
                            ("libreCalphad", "pycalphad", "pycalphad-xml", "espei", "emcee",
                              "numpy", "scipy", "symengine", "matplotlib")}}
    if args.constrain_melt:
        results["melt_constraint"] = {
            "temperature_K": parent_target[-1],
            "source": next(row.file for row in rows if row.role == "melting check"),
            "scales": dict(zip(MELT_NAMES, MELT_SCALES, strict=True)),
            "scaled_bounds_abs": dict(zip(MELT_NAMES, MELT_LIMITS, strict=True)),
        }
    if args.desai:
        results["transition_selections"] = {
            fold: {"base_fold": base_fold, "selection": selection}
            for fold, (base_fold, selection) in scenarios.items()
        }
    write_json(output / "results.json", results)
    write_report(output, expressions, results, all_scores, all_curves, reloaded_curves, benchmarks)
    result_files = sorted(path for path in output.rglob("*") if path.is_file() and path != marker)
    write_json(output / "manifest.json", {path.relative_to(output).as_posix(): digest(path)
                                         for path in result_files})
    marker.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("datasets", "seed", "control", "output"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--include-morris", action="store_true",
                        help="Fit both Morris Table 2 branches and run whole-acquisition holdout controls")
    parser.add_argument("--constrain-melt", action="store_true",
                        help="Add matched liquid-offset fits with imposed δ–liquid Gibbs equality")
    parser.add_argument("--include-ferrier", action="store_true",
                        help="Add Ferrier–Olette δ/liquid drops and paired whole-acquisition holdouts")
    parser.add_argument("--desai", action="store_true",
                        help="Run matched imposed-melt refits with alternative γ→δ selections")
    args = parser.parse_args()
    if args.constrain_melt and not args.include_morris:
        parser.error("--constrain-melt requires --include-morris")
    if args.include_ferrier and not args.constrain_melt:
        parser.error("--include-ferrier requires --include-morris --constrain-melt")
    if args.desai and not args.include_ferrier:
        parser.error("--desai requires --include-ferrier and its dependencies")
    run(args)


if __name__ == "__main__":
    main()
