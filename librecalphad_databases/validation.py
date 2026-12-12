"""Read-only integrity and declared thermodynamic checks for database releases."""

import argparse
from collections import Counter, defaultdict, deque
from graphlib import CycleError, TopologicalSorter
import json
import math
from pathlib import Path

from pycalphad import Database, Model, variables as v
from symengine import Lambdify


def _symbols(expression):
    return {str(symbol) for symbol in getattr(expression, "free_symbols", ())}


def _record_key(record):
    rows = record["constituent_array"]
    mqmx = record["parameter_type"] == "MQMX"
    key = (
        record["phase_name"],
        tuple(tuple(map(str, row)) if mqmx else tuple(sorted(map(str, row))) for row in rows),
        record["parameter_type"],
        record["parameter_order"],
        str(record.get("diffusing_species") or v.Species(None)),
    )
    if mqmx:
        return key + (
            record["mixing_code"], tuple(record["exponents"]),
            str(record["additional_mixing_constituent"]), record["additional_mixing_exponent"],
        )
    return key


def check_integrity(database):
    """Return all invalid phase/constituent references, duplicate keys and symbol errors."""
    definitions = {name: _symbols(expr) for name, expr in database.symbols.items()}
    allowed = definitions.keys() | {"T", "P", "N"}
    issues = []
    for name, dependencies in definitions.items():
        missing = sorted(dependencies - allowed)
        if missing:
            issues.append(f"symbol {name}: undefined symbols {missing}")
    try:
        TopologicalSorter({
            name: dependencies & definitions.keys() for name, dependencies in definitions.items()
        }).prepare()
    except CycleError as exc:
        issues.append(f"cyclic symbol definitions: {' -> '.join(exc.args[1])}")

    keys = Counter()
    for record in database._parameters.all():
        key = _record_key(record)
        keys[key] += 1
        phase = database.phases.get(record["phase_name"])
        if phase is None:
            issues.append(f"{key}: unknown phase")
        else:
            array = record["constituent_array"]
            if len(array) != len(phase.constituents) or any(
                not row or set(row) - permitted - {v.Species("*")}
                for row, permitted in zip(array, phase.constituents)
            ):
                issues.append(f"{key}: invalid constituent array")
        missing = sorted(_symbols(record["parameter"]) - allowed)
        if missing:
            issues.append(f"{key}: undefined symbols {missing}")
    issues.extend(f"{key}: {count} duplicate parameter records"
                  for key, count in keys.items() if count > 1)
    return issues


def _changed_targets(database, baseline):
    """Return affected phase/array pairs; None means evaluate the entire catalog."""
    if baseline is None or check_integrity(baseline) or any(
        getattr(database, field) != getattr(baseline, field)
        for field in ("phases", "species", "elements", "refstates", "_structure_dict")
    ):
        return None

    current, previous = database.symbols, baseline.symbols
    changed = {name for name in current.keys() | previous.keys()
               if current.get(name) != previous.get(name)}
    consumers = defaultdict(set)
    for definitions in (current, previous):
        for name, expr in definitions.items():
            for symbol in _symbols(expr):
                consumers[symbol].add(name)
    pending = deque(changed)
    while pending:
        found = consumers[pending.popleft()] - changed
        changed.update(found)
        pending.extend(found)

    new_records = {_record_key(r): r["parameter"] for r in database._parameters.all()}
    old_records = {_record_key(r): r["parameter"] for r in baseline._parameters.all()}
    affected = {
        key[:2] for key in new_records.keys() | old_records.keys()
        if new_records.get(key) != old_records.get(key)
        or _symbols(new_records.get(key)) & changed
    }
    # Ordered and disordered phases can borrow each other's parameters.
    linked = set()
    for phase in database.phases.values():
        for key in ("ordered_phase", "disordered_phase"):
            if key in phase.model_hints:
                linked.update((phase.name, phase.model_hints[key]))
    if any(phase in linked for phase, _ in affected):
        return None
    by_phase = defaultdict(list)
    for phase, array in affected:
        by_phase[phase].append(array)
    for phase in by_phase:
        if "mqmqa" in database.phases[phase].model_hints:
            # Catalog states use internal quadruplet fractions, while records
            # name constituents on the database's cation/anion sublattices.
            by_phase[phase] = None
    return by_phase


def _affected_state(state, targets):
    fractions = state["sublattices"]
    if targets is None or targets.get(state["phase"], ()) is None:
        return True
    return any(
        len(array) == len(fractions)
        and all("*" in names or set(names) <= allowed.keys()
                for names, allowed in zip(array, fractions))
        for array in targets.get(state["phase"], ())
    )


def _number(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"expected a finite number, got {value!r}")
    return value


def _site_conditions(model, state):
    fractions = state["sublattices"]
    supplied = {(i, name): _number(value) for i, row in enumerate(fractions)
                for name, value in row.items()}
    sites = {(y.sublattice_index, y.species.name): y for y in model.site_fractions}
    if (len(fractions) != len(model.site_ratios) or supplied.keys() != sites.keys()
            or any(value < 0 for value in supplied.values())
            or any(not math.isclose(sum(row.values()), 1., abs_tol=1e-12, rel_tol=0.)
                   for row in fractions)):
        raise ValueError("explicit site fractions must match the active model and sum to one")
    return {sites[key]: value for key, value in supplied.items()}


def check_assessments(database, catalog, *, baseline=None):
    """Return evaluated row labels and failures for the declared property comparisons."""
    states, checks = catalog["states"], catalog["checks"]
    if not checks:
        raise ValueError("assessment catalog contains no checks")
    issues = [f"required phase {phase!r} is missing"
              for phase in catalog.get("required_phases", []) if phase not in database.phases]
    affected = _changed_targets(database, baseline)
    evaluated = []
    selected, models, site_conditions, evaluators = {}, {}, {}, {}
    for label, check in checks.items():
        try:
            terms = check["terms"]
            if not terms or any(name not in states for name in terms):
                raise ValueError("terms must name declared states")
            if not check["source"].strip():
                raise ValueError("source must identify the provenance")
            temperature, pressure = _number(check["T"]), _number(check["P"])
            if temperature <= 0 or pressure <= 0:
                raise ValueError("T and P must be positive")
            prop = check["property"]
            if prop not in ("GM", "HM", "SM", "CPM", "VM", "DGM_DP"):
                raise ValueError("property must be GM, HM, SM, CPM, VM or DGM_DP")
            coefficients = {name: _number(coefficient) for name, coefficient in terms.items()}
            if any(coefficient == 0 for coefficient in coefficients.values()):
                raise ValueError("omit states with a zero coefficient")
            criteria = {"expected", "above", "below"} & check.keys()
            if len(criteria) != 1:
                raise ValueError("declare exactly one of expected, above or below")
            criterion = criteria.pop()
            expected = _number(check[criterion])
            if criterion == "expected":
                tolerance = _number(check["atol"])
                if tolerance < 0:
                    raise ValueError("atol must be nonnegative")
            for name in terms:
                if name not in selected:
                    selected[name] = _affected_state(states[name], affected)
            if not any(selected[name] for name in terms):
                continue
            evaluated.append(label)
            values = []
            for name, coefficient in coefficients.items():
                state = states[name]
                phase, components = state["phase"], tuple(state["components"])
                model_key = (phase, components)
                if model_key not in models:
                    models[model_key] = Model(database, components, phase)
                model = models[model_key]
                if name not in site_conditions:
                    site_conditions[name] = _site_conditions(model, state)
                evaluator_key = (model_key, prop)
                if evaluator_key not in evaluators:
                    expression = model.GM.diff(v.P) if prop == "DGM_DP" else getattr(model, prop)
                    evaluators[evaluator_key] = Lambdify([v.T, v.P, *model.site_fractions], expression)
                sites = [site_conditions[name][site] for site in model.site_fractions]
                value = evaluators[evaluator_key]([temperature, pressure, *sites]).item()
                values.append(_number(value) * coefficient)
            observed = _number(math.fsum(values))
            if criterion == "expected":
                passed = math.isclose(observed, expected, abs_tol=tolerance, rel_tol=0.)
            else:
                passed = observed > expected if criterion == "above" else observed < expected
            if not passed:
                issues.append(f"{label}: {prop} = {observed:.16g}, {criterion} {expected}")
        except (AttributeError, ArithmeticError, KeyError, TypeError, ValueError) as exc:
            issues.append(f"{label}: {exc}")
    return evaluated, issues


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("--catalog", type=Path, help="JSON catalog of assessment checks")
    parser.add_argument("--against", type=Path, help="baseline database for impact selection")
    args = parser.parse_args(argv)
    if args.against and not args.catalog:
        parser.error("--against requires --catalog")
    try:
        database = Database(args.database)
        issues = check_integrity(database)
        if args.catalog and not issues:
            catalog = json.loads(args.catalog.read_text(encoding="utf-8"))
            baseline = Database(args.against) if args.against else None
            evaluated, issues = check_assessments(database, catalog, baseline=baseline)
            print(f"Evaluated {len(evaluated)} of {len(catalog['checks'])} declared assessment checks.")
        elif not issues:
            print("Database integrity checks passed.")
    except (OSError, KeyError, TypeError, ValueError) as exc:
        parser.error(str(exc))
    for issue in issues:
        print(issue)
    return int(bool(issues))


if __name__ == "__main__":
    raise SystemExit(main())
