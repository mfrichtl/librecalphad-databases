"""Synthetic runtime tables only: never import/discover a live reference plugin."""

from copy import deepcopy
import json

import pytest
import sympy as sp

from librecalphad_databases.endmember_audit import (
    AuditCheck,
    EndmemberTarget,
    audit_endmember_export,
)
from librecalphad_databases.endmember_runtime_audit import compare_runtime_reference


def model_expression(entry):
    temperature = sp.Symbol("T")
    model = entry["symbolic"]
    return sp.Piecewise(
        (model["a"][0] * temperature,
         sp.And(temperature > 0, temperature < model["upper"][0])),
        (0, True),
    )


def alias_expression(alias):
    temperature = sp.Symbol("T")
    return sp.Piecewise(
        (sp.Symbol(alias), sp.And(temperature > 0, temperature < 10000)),
        (0, True),
    )


@pytest.fixture
def case():
    phase, constituents = "B2", (("AL",), ("NI",))
    source_key, runtime_key = "compound", (phase, constituents)
    check = AuditCheck("runtime.reference", EndmemberTarget(phase, constituents))
    registry = {
        source_key: {"symbolic": {"a": [2, "fit", 7], "upper": [1000, "fix"]}},
        "unrelated": {"anything": 123},
    }
    runtime = {runtime_key: model_expression(registry[source_key])}
    options = {
        "registry_key": source_key, "runtime_key": runtime_key,
        "runtime_name": "synthetic.plugin.stable",
        "build_expected": model_expression,
        "expectation_basis": "synthetic a*T, 0<T<upper; no normalization",
        "comparison": "symbolic_structure",
    }
    return check, registry, runtime, options


def compare(case, **overrides):
    check, registry, runtime, options = case
    return compare_runtime_reference(check, registry, runtime, **(options | overrides))


@pytest.mark.parametrize("parameter,value", [("a", 3), ("upper", 1200)])
def test_stale_coefficients_and_piecewise_boundaries_are_detected(
    case, parameter, value
):
    _, registry, _, options = case
    registry[options["registry_key"]]["symbolic"][parameter][0] = value
    result = compare(case)
    assert result.status == "failed"
    assert result.code == "RUNTIME_REFERENCE_MISMATCH"
    assert result.severity == "error"
    assert result.expected != result.observed
    assert "may indicate" in result.message  # Do not diagnose caching as fact.


@pytest.mark.parametrize("missing", ["registry", "runtime"])
def test_unavailable_inputs_do_not_invoke_builder(case, missing):
    check, registry, runtime, options = case
    def unexpected_builder(entry):
        pytest.fail("Builder must not run without both input dictionaries.")
    options["build_expected"] = unexpected_builder
    result = compare_runtime_reference(
        check, None if missing == "registry" else registry,
        None if missing == "runtime" else runtime, **options,
    )
    assert result.code == "RUNTIME_INPUT_NOT_SUPPLIED"
    assert result.status == "not_checked"


def test_builder_receives_numeric_infinite_bounds_and_preserves_relational_masks(case):
    lower = -float("inf")
    _, registry, runtime, options = case
    entry = registry[options["registry_key"]]
    entry["symbolic"]["temp_bounds"] = [lower, float("inf")]
    temperature = sp.Symbol("T")
    expression = sp.Piecewise(
        (2 * temperature, sp.And(temperature > lower, temperature < sp.oo)),
        (0, True),
    )
    runtime[options["runtime_key"]] = expression
    before = deepcopy(registry)
    def builder(source):
        assert source["symbolic"]["temp_bounds"] == [lower, float("inf")]
        source["symbolic"]["temp_bounds"][1] = 5000
        return expression
    result = compare(case, build_expected=builder)
    assert result.status == "passed"
    assert "oo" in result.expected["text"]
    assert json.loads(json.dumps(result.to_dict(), allow_nan=False)) == result.to_dict()
    assert registry == before
    runtime[options["runtime_key"]] = expression.xreplace({sp.oo: sp.Integer(5000)})
    assert compare(case, build_expected=builder).status == "failed"


@pytest.mark.parametrize("kind", [
    "wrong_symbol",
    "wrong_mask",
])
def test_alias_symbol_and_masks_cannot_be_silently_resolved_or_discarded(case, kind):
    check, _, _, options = case
    temperature = sp.Symbol("T")
    symbol = sp.Symbol("GHSEREXAMPLE")
    if kind == "wrong_symbol":
        observed = alias_expression("GHSEROTHER")
    else:
        condition = sp.And(temperature > 0, temperature < 9000)
        observed = sp.Piecewise((symbol, condition), (0, True))
    result = compare_runtime_reference(
        check, {"alias": "GHSEREXAMPLE"}, {"runtime": observed}, **(options | {
            "registry_key": "alias", "runtime_key": "runtime",
            "build_expected": alias_expression,
        }),
    )
    assert result.status == "failed"


@pytest.mark.parametrize("expected,observed,tolerance,matches", [
    (0, sp.Rational(1, 10**400), 1e-8, False),
    (7, 8, 0.125, True),
    (8, 7, 0.125, True),
    (7, 8, 0.124, False),
    (1, 1 + 5e-9, 0, False),
])
def test_normalized_numeric_tolerance_is_symmetric_relative_and_has_no_absolute_floor(
    case, expected, observed, tolerance, matches
):
    _, _, runtime, options = case
    runtime[options["runtime_key"]] = observed
    result = compare(
        case, build_expected=lambda entry: expected,
        comparison="representation_normalized", relative_tolerance=tolerance,
    )
    assert (result.status == "passed") is matches
    assert result.evidence["relative_tolerance"] == tolerance
    assert result.evidence["absolute_tolerance"] == 0
    json.dumps(result.to_dict(), allow_nan=False)


def test_close_commutative_terms_use_a_complete_matching_not_greedy_order(case):
    _, _, runtime, options = case
    temperature = sp.Symbol("T")
    def expression(coefficients):
        return sp.Add(*(sp.Mul(value, temperature, evaluate=False)
                        for value in coefficients), evaluate=False)
    expected = expression((sp.Integer(1), sp.Rational(102, 100)))
    observed = expression((sp.Rational(101, 100), sp.Rational(99, 100)))
    runtime[options["runtime_key"]] = observed
    result = compare(
        case, build_expected=lambda entry: expected,
        comparison="representation_normalized", relative_tolerance=0.02,
    )
    assert result.status == "passed"
    runtime[options["runtime_key"]] = expression((sp.Rational(99, 100),) * 2)
    assert compare(
        case, build_expected=lambda entry: expected,
        comparison="representation_normalized", relative_tolerance=0.02,
    ).status == "failed"


@pytest.mark.parametrize("kind", [
    "and_order",
    "relation_direction",
    "numeric_precision",
])
def test_normalized_comparison_ignores_only_declared_representation_differences(
    case, kind
):
    _, _, runtime, options = case
    temperature = sp.Symbol("T")
    if kind == "and_order":
        expected = sp.Piecewise(
            (1, sp.And(temperature >= 0, temperature < 10000)), (0, True)
        )
        observed = sp.Piecewise(
            (1.0, sp.And(temperature < 10000.0, temperature >= 0.0)), (0.0, True)
        )
    elif kind == "relation_direction":
        expected = sp.Piecewise((1, sp.Ge(temperature, 0, evaluate=False)), (0, True))
        observed = sp.Piecewise(
            (1.0, sp.Le(0.0, temperature, evaluate=False)), (0, True)
        )
    else:
        expected, observed = sp.Float("0.5", 20), sp.Float("0.5", 60)
    runtime[options["runtime_key"]] = observed
    result = compare(
        case, build_expected=lambda entry: expected,
        comparison="representation_normalized",
    )
    assert result.status == "passed"


def test_plugin_and_consumer_tables_are_separate_checks(case):
    check, registry, plugin, options = case
    consumer = {options["runtime_key"]: sp.Integer(123)}
    consumer_check = AuditCheck("runtime.consumer", check.target)
    findings = [
        compare(case),
        compare_runtime_reference(
            consumer_check, registry, consumer,
            **(options | {"runtime_name": "synthetic.consumer.stable"}),
        ),
    ]
    report = audit_endmember_export([check, consumer_check], findings)
    assert report["summary"]["counts"]["passed"] == 1
    assert report["summary"]["counts"]["failed"] == 1
    assert findings[0].evidence["runtime_name"] != findings[1].evidence["runtime_name"]
    assert plugin[options["runtime_key"]] == model_expression(
        registry[options["registry_key"]]
    )
