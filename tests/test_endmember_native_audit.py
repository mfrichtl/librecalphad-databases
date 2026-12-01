"""Native transfer checks use only synthetic, in-memory pycalphad databases."""

from copy import deepcopy
import json
import math

import pytest
from pycalphad import Database, variables as v
import symengine as se
import sympy as sp

from librecalphad_databases.endmember_audit import (
    AuditCheck, EndmemberTarget, audit_endmember_export,
)
from librecalphad_databases.endmember_native_audit import (
    compare_native_magnetic_p, compare_native_parameter, compare_native_phase_hint,
)


P_HINT = "ihj_magnetic_structure_factor"
AFM_HINT = "ihj_magnetic_afm_factor"


def window(value, lower=0, upper=10000):
    return se.Piecewise(
        (se.sympify(value), se.And(v.T >= lower, v.T < upper)), (0, True)
    )


@pytest.fixture
def case():
    phase, constituents, ratios = "B2", (("AL",), ("NI",)), (2, 1)
    db = Database()
    db.add_phase(phase, {P_HINT: 0.25, AFM_HINT: 0}, ratios)
    # Both choices occur on each sublattice so reversed configurations are valid
    # but distinct; no Fe-specific vacancy/site-ratio convention is inferred.
    names = [row[0] for row in constituents]
    db.elements.update(names)
    db.species.update(v.Species(name) for name in names)
    db.add_phase_constituents(phase, [names, names])
    models = {
        "einstein": {"theta": [300, "fit", 7]},
        "xiong": {
            "beta": [2, "fix"], "p": [0.25, "fit", 3],
            "Tc": [1000, "fix"], "Tn": [50, "fix"],
        },
        "two-state": {
            "expression": "a + b*T", "a": [10000, "fix"], "b": [5, "fit", 99],
            "symbols": ["WRONG"], "variable_values": [999, 888],
        },
    }
    values = {"THETA": math.log(300), "BMAGN": 2, "TC": 1000, "NT": 50,
              "GD": 10000 + 5 * v.T}
    for kind, value in values.items():
        db.add_parameter(kind, phase, constituents, 0, window(value))
    return EndmemberTarget(phase, constituents), models, db, ratios


def compare(case, kind="THETA", **kwargs):
    target, models, db, _ = case
    options = {
        "parameter_type": kind, "temperature_bounds": (0, 10000),
        "normalization_basis": "synthetic raw native parameters; no molar scaling",
        "parse_expression": sp.sympify,
    }
    options.update(kwargs)
    return compare_native_parameter(
        AuditCheck(f"native.{kind}", target), models, db, **options
    )


def matching_row(case, kind):
    target, _, db, _ = case
    return db.search(lambda row: row["phase_name"] == target.phase
                     and row["parameter_type"] == kind)[0]


@pytest.mark.parametrize("kind", ["THETA", "BMAGN", "TC", "NT", "GD"])
def test_named_native_transfer_and_strict_report(case, kind):
    target, models, db, ratios = case
    before = deepcopy((
        models, db._parameters.all(), db.phases[target.phase].model_hints
    ))
    result = compare(case, kind)
    assert result.status == "passed"
    assert result.code == "NATIVE_PARAMETER_MATCH"
    assert result.expected == result.observed
    assert result.evidence["site_ratios"] == list(ratios)
    assert result.evidence["scope"] == "direct_seed_records"
    assert result.evidence["normalization_basis"].startswith("synthetic raw")
    report = audit_endmember_export([result.check], [result])
    assert json.loads(json.dumps(report, allow_nan=False)) == report
    assert (models, db._parameters.all(), db.phases[target.phase].model_hints) == before


def test_gd_uses_named_coefficients_not_optimizer_vectors(case):
    _, models, _, _ = case
    result = compare(case, "GD")
    assert result.evidence["gd_named_coefficients"] == {"a": 10000, "b": 5}
    models["two-state"]["b"][0] = 6
    changed = compare(case, "GD")
    assert changed.status == "failed"
    assert changed.code == "NATIVE_PARAMETER_MISMATCH"
    assert changed.evidence["gd_named_coefficients"]["b"] == 6
    assert "888" not in changed.expected["text"]


@pytest.mark.parametrize("changed,code", [
    (False, "NATIVE_PARAMETER_DUPLICATE"), (True, "NATIVE_PARAMETER_CONFLICT"),
])
def test_duplicate_and_conflicting_records_are_never_summed_or_overwritten(
    case, changed, code
):
    target, _, db, _ = case
    value = window(99) if changed else matching_row(case, "THETA")["parameter"]
    db.add_parameter("THETA", target.phase, target.constituent_array, 0, value)
    before = deepcopy(db._parameters.all())
    result = compare(case)
    assert result.status == "failed"
    assert result.code == code
    assert result.evidence["candidate_count"] == 2
    assert len(result.observed) == 2
    assert db._parameters.all() == before


def test_tc_and_nt_can_coexist_but_explicit_forbidden_scope_is_checked(case):
    assert compare(case, "NT").status == "passed"
    result = compare(case, "NT", forbidden_parameter_types=("TC",))
    assert result.status == "failed"
    assert result.code == "NATIVE_FORBIDDEN_PARAMETER_PRESENT"
    assert result.evidence["forbidden_types_found"] == ["TC"]
    _, _, db, _ = case
    db._parameters.remove(lambda row: row["parameter_type"] == "TC")
    assert compare(case, "NT", forbidden_parameter_types=("TC",)).status == "passed"


def test_xml_precision_rounding_passes_without_altering_parameters(case):
    _, models, db, _ = case
    models["einstein"]["theta"][0] = 293.5530227028929
    row = matching_row(case, "THETA")
    db._parameters.update(
        {"parameter": window(5.68205827952035, upper=10000.0)}, doc_ids=[row.doc_id]
    )
    before = deepcopy(db._parameters.all())
    assert compare(case, "THETA").status == "passed"
    assert compare(case, "THETA", relative_tolerance=0).status == "failed"
    assert db._parameters.all() == before


def test_gd_parser_is_explicit_and_errors_are_not_swallowed(case):
    assert compare(case, "GD", parse_expression=None).status == "unsupported"
    assert compare(
        case, "GD", parse_expression=lambda text: text
    ).status == "unsupported"
    def unsupported(text):
        raise NotImplementedError("synthetic unsupported expression")
    assert compare(case, "GD", parse_expression=unsupported).status == "unsupported"
    def broken(text):
        raise KeyError("parser configuration")
    with pytest.raises(KeyError, match="parser configuration"):
        compare(case, "GD", parse_expression=broken)


def test_fitted_p_and_activation_hints_are_separate_read_only_checks(case):
    target, models, db, _ = case
    before = deepcopy(db.phases[target.phase].model_hints)
    checks = [AuditCheck(name, target) for name in ("native.p", "native.activation")]
    p = compare_native_magnetic_p(
        checks[0], models, db, hint_name=P_HINT,
        expectation_basis="synthetic fitted p versus selected phase-wide hint",
    )
    activation = compare_native_phase_hint(
        checks[1], db, hint_name=AFM_HINT, expected=0,
        expectation_basis="declared Xiong activation; not installed-formula validation",
    )
    assert p.status == activation.status == "passed"
    assert p.model == "xiong" and p.parameter == "p"
    models["xiong"]["p"][0] = 0.331
    mismatch = compare_native_magnetic_p(
        checks[0], models, db, hint_name=P_HINT, expectation_basis="synthetic fitted p",
    )
    assert mismatch.code == "NATIVE_PHASE_HINT_MISMATCH"
    assert mismatch.expected == 0.331 and mismatch.observed == 0.25
    report = audit_endmember_export(checks, [mismatch, activation])
    assert report["summary"]["counts"]["failed"] == 1
    assert report["summary"]["counts"]["passed"] == 1
    assert db.phases[target.phase].model_hints == before
