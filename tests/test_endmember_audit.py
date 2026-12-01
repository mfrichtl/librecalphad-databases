"""The report contract is independent of live databases, plugins, and elements."""

from dataclasses import FrozenInstanceError
import json

from librecalphad_databases.endmember_audit import (
    AuditCheck,
    AuditFinding,
    EndmemberTarget,
    audit_endmember_export,
)
import pytest


@pytest.fixture
def check():
    return AuditCheck("native.THETA", EndmemberTarget("BCC_A2", (("FE",), ("VA",))))


def finding(check, status="passed", **kwargs):
    return AuditFinding(
        check, code="NATIVE_PARAMETER_COMPARED", status=status,
        message="Compared the supplied values.", **kwargs,
    )


@pytest.mark.parametrize(
    "phase,constituents",
    [
    ("BCC_A2", (("FE",), ("VA",))),
    ("COMPOUND", (("AL2O3",),)),
],
)
def test_targets_preserve_sublattices_and_species(phase, constituents):
    original = [list(sublattice) for sublattice in constituents]
    target = EndmemberTarget(phase, original)
    original[0][0] = "CHANGED"

    assert target.constituent_array == constituents
    assert target.to_dict() == {
        "phase": phase, "constituent_array": [list(row) for row in constituents],
    }
    with pytest.raises(FrozenInstanceError):
        target.phase = "CHANGED"


def test_failure_does_not_hide_incomplete_scope(check):
    second = AuditCheck("reference.registry", check.target)
    report = audit_endmember_export([check, second], [finding(check, "failed")])

    assert report["summary"]["status"] == "failed"
    assert report["summary"]["complete"] is False
    assert report["summary"]["counts"]["failed"] == 1
    assert report["summary"]["counts"]["not_checked"] == 1


def test_duplicate_or_undeclared_findings_are_rejected(check):
    with pytest.raises(ValueError, match="Duplicate finding"):
        audit_endmember_export([check], [finding(check), finding(check)])
    with pytest.raises(ValueError, match="undeclared check"):
        audit_endmember_export([], [finding(check)])


def test_report_is_a_detached_strict_json_snapshot(check):
    expected = {"theta": [300.0], "symbol": "log(300)"}
    evidence = {"source_hashes": {"fit": "example-hash"}}
    provenance = {"versions": {"example": "1.0"}}
    result = finding(
        check, expected=expected, observed=300.0, evidence=evidence,
        model="einstein", parameter="theta",
    )
    expected["theta"].append(999)
    evidence["source_hashes"]["fit"] = "changed"
    report = audit_endmember_export([check], [result], provenance=provenance)
    provenance["versions"]["example"] = "changed"

    assert report["findings"][0]["expected"]["theta"] == [300.0]
    assert report["findings"][0]["evidence"]["source_hashes"]["fit"] == "example-hash"
    assert report["provenance"]["versions"]["example"] == "1.0"
    assert json.loads(json.dumps(report, allow_nan=False)) == report
    report["findings"][0]["expected"]["theta"].append(555)
    assert result.expected["theta"] == [300.0]
    assert audit_endmember_export([check], [result]) == audit_endmember_export(
        [check], [result]
    )
