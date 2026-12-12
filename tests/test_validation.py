import json
from pathlib import Path

from pycalphad import Database
from symengine import Symbol

from librecalphad_databases.db_utils import load_database
from librecalphad_databases.validation import check_assessments, check_integrity


def test_integrity_scans_the_installed_database_and_names_bad_records():
    database = load_database("LC-steels-thermo.xml")
    assert check_integrity(database) == []

    database.add_parameter("G", "MISSING_PHASE", [["C"]], 0, Symbol("MISSING_SYMBOL"))
    database.add_parameter("G", "GAS", [["VA"]], 0, 0)
    database.add_parameter("G", "GAS", [["C"]], 0, 0)
    database.symbols.update(CYCLE1=Symbol("CYCLE2"), CYCLE2=Symbol("CYCLE1"))
    issues = "\n".join(check_integrity(database))
    assert "MISSING_PHASE" in issues and "unknown phase" in issues
    assert "MISSING_SYMBOL" in issues and "undefined symbols" in issues
    assert "GAS" in issues and "invalid constituent array" in issues
    assert "duplicate parameter records" in issues
    assert "cyclic symbol definitions" in issues


def test_installed_catalog_and_scoped_selection_reach_indirect_consumers():
    catalog_path = Path(__file__).resolve().parents[1] / "validation/lc-steels.json"
    catalog = json.loads(catalog_path.read_text())
    original = load_database("LC-steels-thermo.xml")
    evaluated, issues = check_assessments(original, catalog)
    assert evaluated == list(catalog["checks"])
    assert issues == []

    changed = load_database("LC-steels-thermo.xml")
    assert check_assessments(changed, catalog, baseline=original) == ([], [])
    # GGRAC indirectly consumes GHSERCC. Even unchanged carbon gas and diamond
    # must be reevaluated when their comparator (graphite) changes.
    changed.symbols["GHSERCC"] += 100.
    evaluated, issues = check_assessments(changed, catalog, baseline=original)
    assert "graphite enthalpy reference" in evaluated
    assert "carbon gas formation enthalpy" in evaluated
    assert "diamond formation Gibbs energy" in evaluated
    assert "carbon liquid below graphite Gibbs after crossing" in evaluated
    assert "carbon gas room-temperature entropy" not in evaluated
    assert "Fe gas high-temperature Cp" not in evaluated
    assert any(issue.startswith("diamond formation Gibbs energy:") for issue in issues)
    changed.phases.pop("BCC_A2")
    _, issues = check_assessments(changed, catalog, baseline=original)
    assert "required phase 'BCC_A2' is missing" in issues


def test_assessment_conditions_preserve_compound_order_and_molar_basis():
    database = Database("ELEMENT AL FCC_A1 26.98 0 0 !\nELEMENT NI FCC_A1 58.69 0 0 !")
    database.add_phase("AB", {}, [2, 1])
    database.add_phase_constituents("AB", [["AL", "NI"], ["AL", "NI"]])
    database.add_parameter("G", "AB", [["AL"], ["NI"]], 0, 300)
    database.add_parameter("G", "AB", [["NI"], ["AL"]], 0, 600)
    state = {"phase": "AB", "components": ["AL", "NI"],
             "sublattices": [{"AL": 1, "NI": 0}, {"AL": 0, "NI": 1}]}
    catalog = {
        "states": {"compound": state},
        "checks": {
            "per mole of atoms": {
                "source": "synthetic formula unit of two Al and one Ni",
                "property": "GM", "T": 298.15, "P": 101325,
                "terms": {"compound": 1}, "expected": 100., "atol": 1e-8,
            }
        },
    }
    assert check_assessments(database, catalog) == (["per mole of atoms"], [])
    state["sublattices"].reverse()
    _, issues = check_assessments(database, catalog)
    assert "GM = 200" in issues[0]


def test_mqm_exchange_exponents_distinguish_records_and_trigger_phase_checks():
    catalog_path = Path(__file__).resolve().parents[1] / "validation/lc-steels.json"
    catalog = json.loads(catalog_path.read_text())
    original = load_database("LC-steels-thermo.xml")
    changed = load_database("LC-steels-thermo.xml")
    exchange, other = [r for r in changed._parameters.all() if r["parameter_type"] == "MQMX"]
    assert exchange["exponents"] != other["exponents"]
    exchange["parameter"] += Symbol("P") * 1e-6
    changed._parameters.update(dict(exchange), doc_ids=[exchange.doc_id])
    evaluated, issues = check_assessments(changed, catalog, baseline=original)
    assert "liquid Fe-1.91 mass percent C molar volume" in evaluated
    assert any(issue.startswith("liquid Fe-1.91 mass percent C molar volume:") for issue in issues)

    exchange["exponents"] = other["exponents"]
    changed._parameters.update(dict(exchange), doc_ids=[exchange.doc_id])
    assert any("duplicate parameter records" in issue for issue in check_integrity(changed))
