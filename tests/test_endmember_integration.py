"""Read-only integration contracts, three-way conflicts, and review freshness."""

from copy import deepcopy
import hashlib
import json
import subprocess
import sys

import pytest
from pycalphad import Database, variables as v
import symengine as se

from librecalphad_databases.endmember_audit import EndmemberTarget
from librecalphad_databases.endmember_implementation import (
    EndmemberImplementationPlan, _copy_database,
)
from librecalphad_databases.endmember_integration import (
    apply_endmember_integration,
    build_endmember_change_set,
    plan_endmember_integration,
)
from librecalphad_databases.endmember_integration_io import (
    apply_endmember_integration_files, load_endmember_change_set,
)


def set_parameter(dbf, phase, array, value, kind="G", order=0):
    ids = [r.doc_id for r in dbf._parameters.all()
           if r["phase_name"] == phase and
           [[s.name for s in row] for row in r["constituent_array"]] == array and
           r["parameter_type"] == kind]
    dbf._parameters.remove(doc_ids=ids)
    dbf.add_parameter(kind, phase, array, order, value)


@pytest.fixture
def case():
    phase, array, ratios = "COMPOUND", [["AL"], ["NI"]], [2, 1]
    baseline = Database()
    baseline.elements.update(["FE", "VA", "AL", "NI"])
    baseline.species.update(v.Species(name) for name in baseline.elements)
    baseline.add_phase(phase, {}, ratios)
    baseline.add_phase_constituents(phase, [["FE", "AL"], ["VA", "NI"]])
    baseline.add_parameter("G", phase, array, 0, se.Symbol("REF"))
    baseline.add_parameter("L", phase, [["FE", "AL"], ["NI"]], 1, 123)
    baseline.add_phase("OTHER", {}, [1])
    baseline.add_phase_constituents("OTHER", [["FE", "NI"]])
    baseline.add_parameter("G", "OTHER", [["FE"]], 0, 900)
    baseline.symbols.update(REF=100, UNUSED=200)
    baseline.refstates["FE"] = {"phase": phase, "mass": 50., "H298": 0., "S298": 0.}
    proposed = _copy_database(baseline)
    proposed.symbols["REF"] = 300
    set_parameter(proposed, phase, array, se.Symbol("REF") + 5)
    registry = {"chosen": {"A": [1., "fix"]}, "unrelated": {"keep": 1}}
    updated = {**deepcopy(registry), "chosen": {"A": [2., "fix"]}}
    plan = EndmemberImplementationPlan(
        target=EndmemberTarget(phase, array), site_ratios=ratios,
        parameter_types=("G",), absent_parameter_types=("GD",), symbols=("REF",),
        registry_keys=("chosen",), normalization_basis="declared per mole atoms",
        reference_convention="explicit fixture convention", review_reason="unit test",
    )
    return baseline, proposed, registry, updated, plan


def build(case, **kwargs):
    baseline, proposed, registry, updated, plan = case
    return build_endmember_change_set(
        baseline, proposed, plan=plan, baseline_registry=registry,
        proposed_registry=updated, source_id="fixture-stage-001",
        source_mode="hypothetical_preview", **kwargs,
    )


def plan_current(case, changes=None, current=None, registry=None):
    return plan_endmember_integration(
        changes or build(case), current if current is not None else case[0],
        current_registry=registry if registry is not None else case[2],
    )


@pytest.mark.parametrize("resource", ["symbol", "parameter", "registry"])
def test_overlapping_edit_is_a_conflict_and_stale(case, resource):
    current, registry = _copy_database(case[0]), deepcopy(case[2])
    if resource == "symbol":
        current.symbols["REF"] = 301
    elif resource == "parameter":
        set_parameter(current, case[4].target.phase,
                      case[4].target.to_dict()["constituent_array"], 999)
    else:
        registry["chosen"] = {"third_party": True}
    result = plan_current(case, current=current, registry=registry)
    assert result["status"] == "conflict"
    assert result["review_freshness"]["status"] == "stale"
    assert next(e for e in result["entries"] if e["identity"]["kind"] == resource)[
        "status"
    ] == "conflict"


def test_changed_explicit_comparator_is_stale_but_not_a_transfer_conflict(case):
    changes = build(case, review_phases=["OTHER"], review_registry_keys=["unrelated"])
    current = _copy_database(case[0])
    set_parameter(current, "OTHER", [["FE"]], 901)
    result = plan_current(case, changes, current=current)
    assert result["status"] == "ready"
    assert result["review_freshness"]["status"] == "stale"
    registry = deepcopy(case[2])
    registry["unrelated"] = {"different": True}
    assert plan_current(case, changes, registry=registry)["review_freshness"][
        "status"
    ] == "stale"


def test_new_shared_consumer_and_alias_invalidate_previous_review(case):
    current = _copy_database(case[0])
    current.symbols["ALIAS"] = se.Symbol("REF") + 1
    set_parameter(current, "OTHER", [["FE"]], se.Symbol("ALIAS"))
    result = plan_current(case, current=current)
    assert result["status"] == "ready"
    assert result["shared_symbol_inventory_changed"] is True
    assert result["review_freshness"]["status"] == "stale"
    assert result["symbol_impact"]["transitive_symbols"] == ["ALIAS", "REF"]
    consumer = result["symbol_impact"]["parameter_consumers"][0]
    assert consumer["record"]["phase"] == "OTHER"
    assert consumer["thermodynamic_status"] == "not_checked"


def test_unselected_symbol_dependency_is_guarded_even_when_scope_already_applied(case):
    for dbf in case[:2]:
        dbf.symbols["HELPER"] = 5
    case[1].symbols["REF"] = 300 + se.Symbol("HELPER")
    changes = build(case)
    current = _copy_database(case[1])
    current.symbols["HELPER"] = 6
    result = plan_current(case, changes, current=current, registry=case[3])
    assert result["status"] == "conflict"
    assert any(g["name"] == "dependency:HELPER" and g["status"] == "conflict"
               for g in result["guards"])


def test_normalized_storage_is_equal_but_tiny_numeric_edit_is_not(case):
    current = _copy_database(case[0])
    current.symbols["REF"] = se.RealDouble(100.)
    assert plan_current(case, current=current)["status"] == "ready"
    current.symbols["REF"] = se.RealDouble(100. + 1e-10)
    assert plan_current(case, current=current)["status"] == "conflict"


def test_imports_do_not_load_science_or_plugins():
    code = '''import sys
class NoScience:
    def find_spec(self, fullname, *args):
        if fullname.split('.')[0] in ('numpy','scipy','espei','refstate','matplotlib',
                                     'sympy','symengine','pycalphad'):
            raise AssertionError(fullname)
sys.meta_path.insert(0, NoScience())
import librecalphad_databases.endmember_integration
import librecalphad_databases.endmember_integration_io
'''
    process = subprocess.run([sys.executable, "-B", "-c", code],
                             capture_output=True, text=True)
    assert process.returncode == 0, process.stderr


def write_bundle(case, root, mode="hypothetical_preview"):
    root.mkdir()
    (root / "inputs").mkdir()
    baseline, proposed, registry, updated, scope = case
    database = "preview.xml" if mode == "hypothetical_preview" else "database.xml"
    registry_name = ("registry-preview.json" if mode == "hypothetical_preview"
                     else "LCRefstates.json")
    baseline.to_file(root / "inputs/full-seed.xml")
    proposed.to_file(root / database)
    (root / "inputs/LCRefstates.json").write_text(json.dumps(registry))
    (root / registry_name).write_text(json.dumps(updated))
    (root / "plan.json").write_text(json.dumps(scope.to_dict()))
    evidence = {"plan": scope.to_dict(), "mode": mode,
                "assessment_status": "unapproved", "output_database": database,
                "output_registry": registry_name, "candidate_outcome": "not_converged",
                "source_not_checked": ["reference convention"], "input_hashes": {
                    name: hashlib.sha256(
                        (root / "inputs" / name).read_bytes(),
                    ).hexdigest()
                    for name in ("full-seed.xml", "LCRefstates.json")
                }}
    (root / "implementation.json").write_text(json.dumps(evidence))
    (root / "report.html").write_text("<html>fixture report</html>")
    rehash(root, mode)
    return root


def rehash(root, mode="hypothetical_preview"):
    files = {p.relative_to(root).as_posix(): {
        "sha256": hashlib.sha256(p.read_bytes()).hexdigest()
    } for p in root.rglob("*") if p.is_file() and p.name != "manifest.json"}
    (root / "manifest.json").write_text(json.dumps({
        "completion_status": "complete", "assessment_status": "unapproved",
        "mode": mode, "files": files,
    }))


@pytest.mark.parametrize("mode", ["hypothetical_preview", "implementation_review"])
def test_bundle_loader_hash_verifies_all_artifacts_and_retains_source_status(
    case, tmp_path, mode
):
    root = write_bundle(case, tmp_path / "review", mode)
    before = {p.relative_to(root).as_posix(): p.read_bytes()
              for p in root.rglob("*") if p.is_file()}
    changes = load_endmember_change_set(root, trusted_inputs=True,
                                        review_phases=["OTHER"])
    data = changes.to_dict()
    assert data["source"]["integrity"] == "hash_verified_bundle"
    assert data["source"]["mode"] == mode
    assert data["assessment_status"] == "unapproved"
    inherited = data["review_findings"][0]["evidence"]
    assert inherited["candidate_outcome"] == "not_converged"
    assert "reference convention" in data["limitations"]
    current = Database(root / "inputs/full-seed.xml")
    assert plan_current(case, changes, current=current)["status"] == "ready"
    assert before == {p.relative_to(root).as_posix(): p.read_bytes()
                      for p in root.rglob("*") if p.is_file()}


@pytest.mark.parametrize("kind", [
    "incomplete",
    "tamper",
    "traversal",
    "symlink",
    "duplicate_json",
])
def test_invalid_or_tampered_bundles_are_refused(case, tmp_path, kind):
    root = write_bundle(case, tmp_path / "review")
    if kind == "incomplete":
        (root / ".incomplete").touch()
    elif kind == "tamper":
        (root / "report.html").write_text("changed after completion")
    elif kind == "symlink":
        (root / "report.html").unlink()
        (tmp_path / "outside").write_text("<html>fixture report</html>")
        (root / "report.html").symlink_to(tmp_path / "outside")
    elif kind == "traversal":
        manifest = json.loads((root / "manifest.json").read_text())
        manifest["files"]["../outside"] = {"sha256": "0" * 64}
        (root / "manifest.json").write_text(json.dumps(manifest))
    else:
        (root / "plan.json").write_text('{"target":1,"target":2}')
        rehash(root)
    with pytest.raises(ValueError):
        load_endmember_change_set(root, trusted_inputs=True)


def test_bundle_change_during_load_is_refused(case, tmp_path, monkeypatch):
    from librecalphad_databases import endmember_integration_io as module

    root = write_bundle(case, tmp_path / "review")
    original = module.build_endmember_change_set

    def edit(*args, **kwargs):
        result = original(*args, **kwargs)
        (root / "report.html").write_text("changed during read")
        rehash(root)
        return result

    monkeypatch.setattr(module, "build_endmember_change_set", edit)
    with pytest.raises(RuntimeError, match="changed"):
        load_endmember_change_set(root, trusted_inputs=True)


def test_bundle_loader_requires_trust_before_reading(tmp_path):
    with pytest.raises(ValueError, match="trusted"):
        load_endmember_change_set(tmp_path / "does-not-exist", trusted_inputs=False)


@pytest.fixture
def application(case):
    changes = build_endmember_change_set(
        case[0], case[1], plan=case[4], baseline_registry=case[2],
        proposed_registry=case[3], source_id="reviewed-fixture",
        source_mode="implementation_review", review_findings=[{
            "kind": "source_implementation", "evidence": {
                "candidate_outcome": "not_converged", "known_Cp_error": 0.5,
            },
        }], limitations=["unresolved reference convention"],
    )
    return case, changes


def apply_case(application, current=None, registry=None, **overrides):
    case, changes = application
    current = case[0] if current is None else current
    registry = case[2] if registry is None else registry
    planning = plan_endmember_integration(changes, current, current_registry=registry)
    options = {
        "current_registry": registry, "proposed_registry": case[3],
        "authorized_change_set_sha256": changes.to_dict()["sha256"],
        "expected_current_sha256": planning["current_sha256"],
        "application_reason": "Explicit isolated scoped transfer, not acceptance",
        "acknowledge_nonconverged": True,
    }
    options.update(overrides)
    return apply_endmember_integration(changes, current, case[1], **options)


@pytest.mark.parametrize("kind", [
    "authorization",
    "conflict",
    "stale",
    "nonconverged",
])
def test_application_refuses_invalid_authorization_or_changed_context(
    application, kind
):
    case, _ = application
    current = _copy_database(case[0])
    options = {}
    if kind == "authorization":
        options["authorized_change_set_sha256"] = "0" * 64
    elif kind == "conflict":
        current.symbols["REF"] = 101
    elif kind == "stale":
        # A new consumer creates stale review context without record overlap.
        set_parameter(current, "OTHER", [["FE"]], se.Symbol("REF"))
    else:
        options["acknowledge_nonconverged"] = False
    original = _copy_database(current)
    with pytest.raises(ValueError):
        apply_case(application, current, **options)
    assert current.symbols == original.symbols
    assert current._parameters.all() == original._parameters.all()


def test_already_and_partially_applied_are_idempotent(application):
    case, _ = application
    partial = _copy_database(case[0])
    partial.symbols["REF"] = 300
    result, registry, first = apply_case(application, partial)
    again, updated, second = apply_case(application, result, registry)
    assert first["planning"]["status"] == "ready"
    assert second["planning"]["status"] == "already_applied"
    assert result._parameters.all() == again._parameters.all()
    assert result.symbols == again.symbols and registry == updated


def test_source_preview_stays_preview_and_cannot_acknowledge_shared_effects(case):
    changes = build(case)
    result, _, evidence = apply_case((case, changes))
    assert result.symbols["REF"] == 300
    assert evidence["mode"] == "hypothetical_preview"
    assert evidence["source"]["mode"] == "hypothetical_preview"
    assert evidence["review_reuse"]["status"] == "not_checked_no_findings"
    with pytest.raises(ValueError, match="preview"):
        apply_case((case, changes), acknowledge_shared_symbols=True)


def test_nonpreview_shared_effects_require_fresh_acknowledgment(case):
    for dbf in case[:2]:
        set_parameter(dbf, "OTHER", [["FE"]], se.Symbol("REF"))
    changes = build_endmember_change_set(
        case[0], case[1], plan=case[4], baseline_registry=case[2],
        proposed_registry=case[3], source_id="shared-fixture",
        source_mode="implementation_review",
    )
    with pytest.raises(ValueError, match="Shared-symbol"):
        apply_case((case, changes))
    _, _, evidence = apply_case((case, changes), acknowledge_shared_symbols=True)
    assert evidence["shared_symbol_acknowledgment_required"] is True
    assert evidence["acknowledge_shared_symbols"] is True
    assert evidence["assessment_status"] == "unapproved"


@pytest.mark.parametrize("which", ["current", "proposed"])
def test_concurrent_object_edits_are_detected_without_discarding_them(
    application, monkeypatch, which
):
    from librecalphad_databases import endmember_implementation as module

    original = module.apply_endmember_implementation

    def edit(*args, **kwargs):
        result = original(*args, **kwargs)
        args[0 if which == "current" else 1].symbols["UNUSED"] = 777
        return result

    monkeypatch.setattr(module, "apply_endmember_implementation", edit)
    with pytest.raises(RuntimeError, match="input changed"):
        apply_case(application)
    case = application[0]
    assert case[0 if which == "current" else 1].symbols["UNUSED"] == 777


@pytest.fixture
def file_application(case, tmp_path):
    source = write_bundle(case, tmp_path / "source", "implementation_review")
    changes = load_endmember_change_set(source, trusted_inputs=True)
    current = Database(source / "inputs/full-seed.xml")
    current.symbols["UNUSED"] = 999
    set_parameter(current, "OTHER", [["FE"]], 901)
    current.to_file(tmp_path / "current.xml")
    registry = deepcopy(case[2])
    registry["unrelated"] = {"keep": 5}
    (tmp_path / "registry.json").write_text(json.dumps(registry))
    options = {
        "source_bundle": source, "current_database": tmp_path / "current.xml",
        "current_registry_file": tmp_path / "registry.json",
        "output_directory": tmp_path / "applied",
        "authorized_change_set_sha256": changes.to_dict()["sha256"],
        "expected_database_sha256": hashlib.sha256(
            (tmp_path / "current.xml").read_bytes(),
        ).hexdigest(),
        "expected_registry_sha256": hashlib.sha256(
            (tmp_path / "registry.json").read_bytes(),
        ).hexdigest(),
        "application_reason": "Apply reviewed fixture without rerunning science",
        "trusted_inputs": True, "acknowledge_nonconverged": True,
    }
    return changes, options


def test_file_application_writes_only_coordinated_copies_and_receipt(file_application):
    changes, options = file_application
    source = options["source_bundle"]
    protected = {p: p.read_bytes() for p in source.rglob("*") if p.is_file()}
    protected.update({p: p.read_bytes() for p in (
        options["current_database"], options["current_registry_file"],
    )})
    evidence = apply_endmember_integration_files(changes, **options)
    output = options["output_directory"]
    result = Database(output / "database.xml")
    registry = json.loads((output / "LCRefstates.json").read_text())
    assert float(result.symbols["REF"]) == 300
    assert float(result.symbols["UNUSED"]) == 999
    assert registry["chosen"] == {"A": [2., "fix"]}
    assert registry["unrelated"] == {"keep": 5}
    assert evidence["XML_preservation"]["status"] == "passed"
    assert evidence["XML_preservation"]["relative_tolerance"] == 1e-8
    assert evidence["registry_preservation"] == "passed"
    assert not (output / "report.html").exists()
    assert not (output / "generation").exists()
    assert not (output / ".incomplete").exists()
    manifest = json.loads((output / "manifest.json").read_text())
    assert manifest["completion_status"] == "complete"
    assert manifest["assessment_status"] == "unapproved"
    assert manifest["installation_status"] == "not_performed"
    for name, item in manifest["files"].items():
        actual = hashlib.sha256((output / name).read_bytes()).hexdigest()
        assert actual == item["sha256"]
    assert protected == {p: p.read_bytes() for p in protected}


@pytest.mark.parametrize("kind", [
    "database_hash",
    "registry_hash",
    "existing",
    "source_rehashed",
])
def test_file_preconditions_fail_without_claiming_an_output(file_application, kind):
    changes, original_options = file_application
    options = dict(original_options)
    if kind in ("database_hash", "registry_hash"):
        options["expected_" + kind.replace("_hash", "_sha256")] = "0" * 64
    elif kind == "existing":
        options["output_directory"].mkdir()
        (options["output_directory"] / "keep").write_text("existing")
    else:
        (options["source_bundle"] / "report.html").write_text("different evidence")
        rehash(options["source_bundle"], "implementation_review")
    with pytest.raises(ValueError):
        apply_endmember_integration_files(changes, **options)
    if kind == "existing":
        assert (options["output_directory"] / "keep").read_text() == "existing"
        assert list(options["output_directory"].iterdir()) == [
            options["output_directory"] / "keep",
        ]
    else:
        assert not options["output_directory"].exists()


@pytest.mark.parametrize("kind", [
    "XML",
    "source_edit",
])
def test_file_failures_keep_incomplete_evidence(file_application, monkeypatch, kind):
    from libreCalphad import atomic_io

    changes, options = file_application
    write_xml = atomic_io.write_xml_atomic

    def xml(path, result):
        write_xml(path, result)
        if kind == "XML":
            modified = Database(path)
            modified.symbols["UNUSED"] = 777
            write_xml(path, modified)
        else:
            (options["source_bundle"] / "report.html").write_text("concurrent edit")
            rehash(options["source_bundle"], "implementation_review")

    monkeypatch.setattr(atomic_io, "write_xml_atomic", xml)
    with pytest.raises((ValueError, RuntimeError)):
        apply_endmember_integration_files(changes, **options)
    output = options["output_directory"]
    assert (output / ".incomplete").exists()
    assert not (output / "manifest.json").exists()
    assert (output / "application.json").exists()
    assert (output / "change-set.json").exists()


def serialization_bundle(case, tmp_path):
    for dbf in case[:2]:
        set_parameter(dbf, "OTHER", [["FE"]], se.Symbol("UNUSED"))
    root = write_bundle(case, tmp_path / "source")
    serialized = Database(root / "preview.xml")
    serialized.symbols["UNUSED"] = se.RealDouble(200 + 1e-10)
    serialized.to_file(root / "preview.xml", if_exists="overwrite")
    evidence = json.loads((root / "implementation.json").read_bytes())
    evidence["full_database_XML_preservation"] = {
        "status": "passed", "comparison": "representation_normalized",
        "relative_tolerance": 1e-8, "absolute_tolerance": 0,
    }
    (root / "implementation.json").write_text(json.dumps(evidence))
    rehash(root)
    return root


def test_explicit_source_serialization_normalization_preserves_destination_exactly(
    case, tmp_path
):
    root = serialization_bundle(case, tmp_path)
    before = {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}
    with pytest.raises(ValueError, match="outside the declared scope"):
        load_endmember_change_set(root, trusted_inputs=True)
    changes = load_endmember_change_set(
        root, trusted_inputs=True, review_phases=["OTHER"],
        source_xml_relative_tolerance=1e-8,
    )
    normalization = changes.to_dict()["source"]["XML_serialization_normalization"]
    assert set(normalization["normalized_symbols"]) == {"UNUSED"}
    assert normalization["relative_tolerance"] == 1e-8
    assert changes.to_dict()["comparison"]["relative_tolerance"] == 0
    current = Database(root / "inputs/full-seed.xml")
    assert plan_current(case, changes, current=current)["review_freshness"][
        "status"
    ] == "unchanged"
    current.symbols["UNUSED"] = se.RealDouble(200 + 5e-11)
    assert plan_current(case, changes, current=current)["review_freshness"][
        "status"
    ] == "stale"
    current.symbols["REF"] = se.RealDouble(100 + 5e-11)
    assert plan_current(case, changes, current=current)["status"] == "conflict"
    output = tmp_path / "applied"
    database = root / "inputs/full-seed.xml"
    registry_file = root / "inputs/LCRefstates.json"
    receipt = apply_endmember_integration_files(
        changes, source_bundle=root, current_database=database,
        current_registry_file=registry_file, output_directory=output,
        authorized_change_set_sha256=changes.to_dict()["sha256"],
        expected_database_sha256=hashlib.sha256(database.read_bytes()).hexdigest(),
        expected_registry_sha256=hashlib.sha256(registry_file.read_bytes()).hexdigest(),
        application_reason="Keep original unselected values despite source rounding",
        trusted_inputs=True, acknowledge_nonconverged=True,
    )
    applied = Database(output / "preview.xml")
    assert float(applied.symbols["UNUSED"]) == 200
    assert receipt["source"]["XML_serialization_normalization"] == normalization
    assert before == {p: p.read_bytes() for p in before}


@pytest.mark.parametrize("kind", [
    "condition",
    "exceeds_proof",
    "registry",
])
def test_source_serialization_normalization_cannot_hide_structural_or_registry_edits(
    case, tmp_path, kind
):
    root = serialization_bundle(case, tmp_path)
    tolerance = 1e-8
    if kind == "condition":
        original = Database(root / "inputs/full-seed.xml")
        original.symbols["UNUSED"] = se.Piecewise(
            (200, se.And(v.T >= 0, v.T < 1000)), (0, True),
        )
        original.to_file(root / "inputs/full-seed.xml", if_exists="overwrite")
        serialized = Database(root / "preview.xml")
        serialized.symbols["UNUSED"] = se.Piecewise(
            (200, se.And(v.T >= 0, v.T < 1000.000001)), (0, True),
        )
        serialized.to_file(root / "preview.xml", if_exists="overwrite")
        evidence = json.loads((root / "implementation.json").read_bytes())
        evidence["input_hashes"]["full-seed.xml"] = hashlib.sha256(
            (root / "inputs/full-seed.xml").read_bytes(),
        ).hexdigest()
        (root / "implementation.json").write_text(json.dumps(evidence))
    elif kind == "exceeds_proof":
        tolerance = 1e-7
    else:
        registry = json.loads((root / "registry-preview.json").read_bytes())
        registry["unrelated"] = {"changed": True}
        (root / "registry-preview.json").write_text(json.dumps(registry))
    rehash(root)
    with pytest.raises(ValueError):
        load_endmember_change_set(root, trusted_inputs=True,
                                  source_xml_relative_tolerance=tolerance)
