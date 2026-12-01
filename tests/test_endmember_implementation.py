"""Explicit-scope transfer works for unary and ordered compound endmembers."""

from dataclasses import replace
import json

import pytest
from pycalphad import Database, variables as v
import symengine as se

from librecalphad_databases.endmember_audit import EndmemberTarget
from librecalphad_databases.endmember_implementation import (
    EndmemberImplementationPlan,
    apply_endmember_implementation,
    inspect_endmember_symbol_impact,
    verify_implementation_roundtrip,
    _copy_database,
)


@pytest.fixture
def transfer(request):
    phase, array, ratios = getattr(request, "param", ("COMPOUND", (("AL",), ("NI",)), (2, 1)))
    seed = Database()
    seed.elements.update(["FE", "VA", "AL", "NI"])
    seed.species.update(v.Species(name) for name in seed.elements)
    seed.add_phase(phase, {}, ratios)
    seed.add_phase_constituents(phase, [["FE", "AL"], ["VA", "NI"]])
    seed.add_parameter("G", phase, array, 0, se.Symbol("REF"))
    seed.add_parameter("G", phase, [["FE"], ["NI"]], 0, 456)
    seed.add_parameter("L", phase, [["FE", "AL"], ["NI"]], 1, 123)
    seed.symbols.update(REF=100, UNUSED=200)
    generated = _copy_database(seed)
    generated.symbols["REF"] = 300
    registry = {"chosen": {"old": True}, "unrelated": {"keep": 1}}
    staged = {"chosen": {"new": True}, "unrelated": {"do_not_copy": 2}}
    plan = EndmemberImplementationPlan(
        target=EndmemberTarget(phase, array), site_ratios=ratios,
        parameter_types=("G",), absent_parameter_types=("GD",), symbols=("REF",),
        registry_keys=("chosen",), normalization_basis="explicit fixture basis",
        reference_convention="declared compound/unary convention", review_reason="test",
    )
    return seed, generated, registry, staged, plan


def apply(transfer, **kwargs):
    seed, generated, registry, staged, plan = transfer
    return apply_endmember_implementation(
        seed, generated, registry=registry, generated_registry=staged,
        plan=plan, **kwargs,
    )


@pytest.mark.parametrize("transfer", [
    pytest.param(("BCC_A2", (("FE",), ("VA",)), (1, 3)), id="unary"),
    pytest.param(("COMPOUND", (("AL",), ("NI",)), (2, 1)), id="compound"),
], indirect=True)
def test_scoped_transfer_preserves_all_inputs_and_unrelated_content(transfer):
    seed, generated, registry, staged, plan = transfer
    original = _copy_database(seed)
    result, updated, evidence = apply(transfer)
    assert seed.symbols == original.symbols
    assert seed._parameters.all() == original._parameters.all()
    assert result is not seed and result.symbols["REF"] == 300
    assert result.symbols is not seed.symbols
    assert result.phases[plan.target.phase] is not seed.phases[plan.target.phase]
    assert result.refstates is not seed.refstates
    assert updated == {"chosen": {"new": True}, "unrelated": {"keep": 1}}
    assert registry["chosen"] == {"old": True}
    assert staged["unrelated"] == {"do_not_copy": 2}
    assert sorted(map(repr, result._parameters.all())) == sorted(
        map(repr, seed._parameters.all())
    )
    assert evidence["unselected_records_preserved"] is True
    assert evidence["assessment_status"] == "unapproved"
    json.dumps(evidence, allow_nan=False)
    again, _, _ = apply_endmember_implementation(
        result, generated, registry=updated, generated_registry=staged, plan=plan,
    )
    assert again._parameters.all() == result._parameters.all()
    assert again.symbols == result.symbols


def test_shared_transitive_symbol_consumers_need_acknowledgment(transfer):
    seed, _, _, _, plan = transfer
    seed.symbols["ALIAS"] = se.Symbol("REF") + 10
    seed.add_parameter("G", plan.target.phase, [["AL"], ["VA"]], 0, se.Symbol("ALIAS"))
    assert len(inspect_endmember_symbol_impact(
        seed, transfer[1], plan=plan,
    )["parameter_consumers"]) == 1
    with pytest.raises(ValueError, match="Shared symbols"):
        apply(transfer)
    result, _, evidence = apply(transfer, acknowledge_shared_symbols=True)
    impact = evidence["symbol_impact"]
    assert impact["transitive_symbols"] == ["ALIAS", "REF"]
    assert len(impact["parameter_consumers"]) == 1
    assert impact["parameter_consumers"][0]["thermodynamic_status"] == "not_checked"
    assert result.symbols["ALIAS"] == seed.symbols["ALIAS"]


def test_ordered_sublattice_identity_is_not_collapsed(transfer):
    seed, generated, registry, staged, plan = transfer
    reversed_plan = replace(plan, target=EndmemberTarget(
        plan.target.phase, tuple(reversed(plan.target.constituent_array)),
    ))
    with pytest.raises(ValueError, match="Ordered target"):
        apply_endmember_implementation(
            seed, generated, registry=registry, generated_registry=staged,
            plan=reversed_plan,
        )


def test_xml_roundtrip_checks_all_records_not_just_selected_target(transfer, tmp_path):
    result, _, _ = apply(transfer)
    # Load a canonical XML seed first so metadata uses the writer's numeric
    # representation. Production always starts from a caller-supplied file.
    path = tmp_path / "db.xml"
    result.to_file(path)
    canonical = Database(path)
    canonical.to_file(tmp_path / "roundtrip.xml")
    loaded = Database(tmp_path / "roundtrip.xml")
    evidence = verify_implementation_roundtrip(canonical, loaded)
    assert evidence["parameter_count"] == 3 and evidence["status"] == "passed"
    loaded.symbols["UNUSED"] = 999
    with pytest.raises(ValueError, match="symbols changed"):
        verify_implementation_roundtrip(canonical, loaded)


@pytest.mark.parametrize("kind", ["nan", "cycle", "unresolved"])
def test_nonfinite_and_unresolved_generated_expressions_are_refused(transfer, kind):
    generated = transfer[1]
    generated.symbols["REF"] = {
        "nan": se.nan, "infinity": se.oo,
        "cycle": se.Symbol("REF") + 1, "unresolved": se.Symbol("MISSING"),
    }[kind]
    with pytest.raises(ValueError):
        apply(transfer)


def test_native_generated_values_are_transferred_without_unary_scaling(transfer):
    seed, generated, registry, staged, plan = transfer
    generated.add_parameter("BMAGN", plan.target.phase,
                            plan.target.constituent_array, 0, 15)
    updated = replace(plan, parameter_types=("G", "BMAGN"))
    result, _, _ = apply_endmember_implementation(
        seed, generated, registry=registry, generated_registry=staged, plan=updated,
    )
    record = [r for r in result._parameters.all() if r["parameter_type"] == "BMAGN"]
    assert len(record) == 1 and float(record[0]["parameter"]) == 15
    assert all(r["parameter_type"] != "BMAGN" for r in seed._parameters.all())
