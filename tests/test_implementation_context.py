"""Explicit interphase definitions and shared-reference endpoint review."""

import json

import pytest
from pycalphad import Database, variables as v
import symengine as se

from librecalphad_databases.endmember_audit import EndmemberTarget
from librecalphad_databases.endmember_implementation import _copy_database
from librecalphad_databases.implementation_context import (
    evaluate_endmember_review_context, load_endmember_review_data,
)


def comparison(identifier, output, phases, solver, terms, components=None, prop="HM"):
    return {"id": identifier, "dataset_output": output, "dataset_phases": phases,
            "dataset_components": components or ["FE", "VA"],
            "solver_endmember": solver, "property": prop, "terms": terms,
            "reference_convention": "explicit fixture fixed-zero convention"}


def term(name, coefficient, **kwargs):
    return {"endmember": name, "coefficient": coefficient, **kwargs}


@pytest.fixture
def context(tmp_path):
    before = Database()
    before.elements.update(["FE", "VA", "AL", "NI"])
    before.species.update(v.Species(name) for name in before.elements)
    for name in ("FE", "AL", "NI"):
        before.refstates[name] = {"phase": "BCC", "mass": 50., "H298": 0., "S298": 0.}
    for phase, constituents, ratios, expression in (
        ("BCC", [["FE", "NI"], ["VA"]], [1, 3], se.Symbol("RFE")),
        ("FCC", [["FE"], ["VA"]], [1, 1], 700 - 2*v.T),
        ("GAS", [["FE"]], [1], se.Symbol("RFE") + 10000 + 3*v.T),
        ("COMPOUND", [["AL"], ["NI"]], [2, 1], 300),
    ):
        before.add_phase(phase, {}, ratios)
        before.add_phase_constituents(phase, constituents)
        array = [[row[0]] for row in constituents]
        before.add_parameter("G", phase, array, 0, expression)
    before.symbols["RFE"] = 100 - v.T
    after = _copy_database(before)
    after.symbols["RFE"] += 50 - 4*v.T
    target = EndmemberTarget("BCC", (("FE",), ("VA",)))
    endpoints = {}
    for name, phase, array, ratios, components in (
        ("bcc", "BCC", [["FE"], ["VA"]], [1, 3], ["FE", "NI", "VA"]),
        ("fcc", "FCC", [["FE"], ["VA"]], [1, 1], ["FE", "VA"]),
        ("gas", "GAS", [["FE"]], [1], ["FE"]),
        ("compound", "COMPOUND", [["AL"], ["NI"]], [2, 1], ["AL", "NI"]),
    ):
        endpoints[name] = {"target": {"phase": phase, "constituent_array": array},
                           "site_ratios": ratios, "components": components}
    config = {"normalization_basis": "declared per mole atoms; no conversion",
              "endmembers": endpoints, "comparisons": [
                  comparison("forward", "DH-BCC-FCC", ["BCC", "FCC"], "bcc",
                             [term("fcc", 1), term("bcc", -1)]),
                  comparison("reverse", "DH-FCC-BCC", ["BCC", "FCC"], "bcc",
                             [term("bcc", 1), term("fcc", -1)]),
                  comparison("increment", "DH", ["BCC"], "bcc",
                             [term("bcc", 1), term("bcc", -1, temperature=298.15)]),
                  comparison("gas_h", "HM", ["GAS"], "gas", [term("gas", 1)],
                             components=["FE"]),
              ]}
    impact = {"parameter_consumers": [{"phase": "GAS", "constituent_array": [["FE"]],
                                        "parameter_type": "G", "parameter_order": 0,
                                        "thermodynamic_status": "not_checked"}]}
    return before, after, target, config, impact, tmp_path


def write_dataset(context, name, output, phases, values, ts=None, gas=False, **extra):
    data = {"components": ["FE"] if gas else ["FE", "VA"], "phases": phases,
            "solver": {"mode": "manual",
                       "sublattice_site_ratios": [1] if gas else [1, 3],
                       "sublattice_configurations": [["FE"]] if gas else
                       [["FE", "VA"]]},
            "conditions": {"T": ts if ts is not None else [300., 600.], "P": 101325},
            "output": output, "values": [[[value] for value in values]],
            "reference": "fixture <script>source</script>", **extra}
    path = context[-1] / name
    path.write_text(json.dumps(data))
    return path


def load(context):
    _, _, target, config, impact, directory = context
    return load_endmember_review_data(directory, target=target,
                                      symbol_impact=impact, configuration=config)


def evaluate(context, data):
    return evaluate_endmember_review_context(context[0], context[1], data=data,
                                             grid=[300., 600.], pressure=101325.)


def test_select_interphase_and_shared_gas_without_refitting_or_mutation(context):
    write_dataset(context, "forward.json", "DH-BCC-FCC", ["BCC", "FCC"], [600, 600])
    write_dataset(context, "reverse.json", "DH-FCC-BCC", ["BCC", "FCC"], [-600, -600])
    write_dataset(context, "gas.json", "HM", ["GAS"], [10100, 10100], gas=True)
    write_dataset(context, "increment.json", "DH", ["BCC"], [0, 0])
    write_dataset(context, "formation.json", "HM_FORM", ["GAS"], [0, 0], gas=True)
    write_dataset(context, "outside.json", "HM", ["FCC"], [0, 0])
    write_dataset(context, "disabled.json", "HM", ["GAS"], [0, 0],
                  gas=True, disabled=True)
    before_symbols = dict(context[0].symbols)
    after_symbols = dict(context[1].symbols)
    data = load(context)
    report = evaluate(context, data)
    statuses = {row["source"]: row["status"] for row in report["inventory"]}
    assert statuses["formation.json"] == "not_checked_missing_mapping"
    assert statuses["outside.json"] == "outside_context"
    assert statuses["disabled.json"] == "disabled"
    assert report["scope_phases"] == ["BCC", "GAS"]
    assert len(report["observations"]) == 8
    for row in report["observations"]:
        expected = {"forward": -50, "reverse": 50, "gas_h": 50, "increment": 0}
        assert row["change"] == pytest.approx(expected[row["comparison"]])
    gas = next(row for row in report["endmember_effects"] if row["id"] == "gas")
    for row in gas["rows"]:
        expected = {"CPM": 0, "GM": 50 - 4*row["temperature"], "HM": 50, "SM": 4}
        assert row["change"] == pytest.approx(expected[row["output"]])
    assert report["consumer_coverage"][0]["thermodynamic_status"] == (
        "sampled_endpoint_only"
    )
    assert context[0].symbols == before_symbols and context[1].symbols == after_symbols
    assert len(context[0].phases["BCC"].constituents[0]) == 2
    json.dumps(report, allow_nan=False)


def test_missing_mapping_does_not_become_a_pass_or_use_label_signs(context):
    context[3]["comparisons"] = []
    context[3]["endmembers"] = {}
    write_dataset(context, "difference.json", "DH-BCC-FCC", ["BCC", "FCC"], [600, 600])
    report = evaluate(context, load(context))
    assert not report["observations"]
    assert report["unmapped_phases"] == ["BCC", "GAS"]
    assert report["consumer_coverage"][0]["thermodynamic_status"] == (
        "not_checked_missing_endmember_mapping"
    )


def test_compound_mapping_uses_declared_site_ratios_not_unary_scaling(context):
    context[4]["parameter_consumers"].append({
        "phase": "COMPOUND", "constituent_array": [["AL"], ["NI"]],
        "parameter_type": "G", "parameter_order": 0,
    })
    report = evaluate(context, load(context))
    compound = next(row for row in report["endmember_effects"]
                    if row["id"] == "compound")
    assert all(row["after"] == pytest.approx(100)
               for row in compound["rows"] if row["output"] == "HM")


def test_unsupported_engine_evidence_does_not_mark_a_consumer_sampled(
    context, monkeypatch
):
    from librecalphad_databases import implementation_context as module

    evaluate_endpoint = module._endmember_values

    def unsupported(dbf, endpoint, requests):
        if endpoint["target"]["phase"] == "GAS":
            raise NotImplementedError("fixture")
        return evaluate_endpoint(dbf, endpoint, requests)

    monkeypatch.setattr(module, "_endmember_values", unsupported)
    write_dataset(context, "gas.json", "HM", ["GAS"], [10100, 10100], gas=True)
    report = evaluate(context, load(context))
    assert report["coverage"]["unavailable_consumer_count"] == 1
    assert all(r["status_after"] == "not_checked_unsupported_model"
               for r in report["observations"])
