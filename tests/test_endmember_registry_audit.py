"""Isolated transfer checks; no live fit, registry, plugin, or database inputs."""

from copy import deepcopy
import json

import pytest

from librecalphad_databases.endmember_audit import (
    AuditCheck,
    EndmemberTarget,
    audit_endmember_export,
)
from librecalphad_databases.endmember_registry_audit import (
    compare_registry_model,
    compare_registry_parameter,
)


@pytest.fixture
def case():
    key = "explicit-compound-key"
    target = EndmemberTarget("B2", (("AL",), ("NI",)))
    fitted = {
        "einstein": {"theta": [300.0, [100, 500], "fit", 7]},
        "symbolic_LT": {
            "expression": "a*T + b*T**4", "temp_bounds": [0, 1811],
            "a": [0.006, "fit", 2], "b": [6.5e-13, "fix"],
            "variable_values": [999, 888],
        },
    }
    registry = {key: deepcopy(fitted), "UNRELATED": {"anything": 123}}
    registry[key]["einstein"]["theta"] = [300, "fix"]
    registry[key]["symbolic_LT"]["variable_values"] = [-1]
    registry[key]["Cp_fits.x"] = [888, 999]
    return target, key, fitted, registry


def parameter(case, *, fitted=None, registry=None, **kwargs):
    target, key, original_fit, original_registry = case
    options = {"registry_key": key, "model": "einstein", "parameter": "theta"}
    options.update(kwargs)
    return compare_registry_parameter(
        AuditCheck("registry.parameter", target),
        original_fit if fitted is None else fitted,
        original_registry if registry is None else registry,
        **options,
    )


def test_explicit_scope_and_round_trip(case):
    target, key, fitted, registry = case
    before = deepcopy((fitted, registry))
    checks = [AuditCheck(name, target) for name in (
        "registry.model.einstein", "registry.theta", "registry.symbolic.a",
        "registry.symbolic.expression", "registry.symbolic.bounds", "later.native",
    )]
    findings = [
        compare_registry_model(
            checks[0], fitted, registry, registry_key=key, model="einstein"
        ),
        compare_registry_parameter(
            checks[1], fitted, registry, registry_key=key,
            model="einstein", parameter="theta",
        ),
        compare_registry_parameter(
            checks[2], fitted, registry, registry_key=key,
            model="symbolic_LT", parameter="a",
        ),
        compare_registry_parameter(
            checks[3], fitted, registry, registry_key=key,
            model="symbolic_LT", parameter="expression", value_kind="literal",
        ),
        compare_registry_parameter(
            checks[4], fitted, registry, registry_key=key,
            model="symbolic_LT", parameter="temp_bounds", value_kind="literal",
        ),
    ]
    report = audit_endmember_export(checks, findings)
    assert report["summary"]["counts"]["passed"] == 5
    assert report["summary"]["status"] == "incomplete"
    assert report["findings"][-1]["code"] == "AUDIT_CHECK_NOT_RUN"
    assert all(row["target"] == target.to_dict() for row in report["findings"])
    assert json.loads(json.dumps(report, allow_nan=False)) == report
    assert (fitted, registry) == before
    assert findings[1].expected == findings[1].observed == 300
    assert findings[1].evidence["registry_key"] == key


def test_unavailable_inputs_differ_from_available_empty_inputs(case):
    target, key, fitted, registry = case
    check = AuditCheck("registry.model", target)
    options = {"registry_key": key, "model": "einstein"}
    for fit_input, registry_input in ((None, registry), (fitted, None), ({}, registry)):
        assert compare_registry_model(
            check, fit_input, registry_input, **options
        ).status == "not_checked"
    assert compare_registry_model(check, fitted, {}, **options).status == "failed"
    registry[key]["einstein"] = {}
    result = compare_registry_model(check, fitted, registry, **options)
    assert result.status == "passed"  # Presence does not certify contents.
    assert parameter(case).code == "REGISTRY_PARAMETER_MISSING"


@pytest.mark.parametrize("expected,observed,matches", [
    ([-float("inf"), float("inf")], [-float("inf"), float("inf")], True),
    ([0, float("inf")], [0, 10000], False),
    ([0, float("inf")], [0, {"kind": "nonfinite", "value": "Infinity"}], False),
])
def test_infinite_temperature_bounds_compare_before_report_encoding(
    case, expected, observed, matches
):
    _, key, fitted, registry = case
    fitted["symbolic_LT"]["temp_bounds"] = expected
    registry[key]["symbolic_LT"]["temp_bounds"] = observed
    before = deepcopy((fitted, registry))
    result = parameter(
        case, model="symbolic_LT", parameter="temp_bounds", value_kind="literal"
    )
    assert (result.status == "passed") is matches
    assert result.expected[-1] == {"kind": "nonfinite", "value": "Infinity"}
    assert json.loads(json.dumps(result.to_dict(), allow_nan=False)) == result.to_dict()
    assert (fitted, registry) == before


def test_named_coefficient_mismatch_is_not_hidden_by_cached_values(case):
    _, key, fitted, registry = case
    registry[key]["symbolic_LT"]["variable_values"] = deepcopy(
        fitted["symbolic_LT"]["variable_values"]
    )
    registry[key]["symbolic_LT"]["a"][0] = 0.007
    result = parameter(case, model="symbolic_LT", parameter="a")
    assert result.status == "failed"
    assert result.expected == 0.006
    assert result.observed == 0.007
