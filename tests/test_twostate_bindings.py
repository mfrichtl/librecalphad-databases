from copy import deepcopy

import numpy as np
from pycalphad import Database, variables as v
import pytest
import symengine as se
import sympy as sp

from librecalphad_databases.db_utils import upsert_db_param_from_models


@pytest.fixture(params=[str, sp.sympify, se.sympify])
def expression_factory(request):
    return request.param


@pytest.mark.parametrize("constituents,ratios", [((("AL",),), (1,)),
                                                 ((("AL",), ("NI",)), (1, 1))])
def test_native_gap_transfer_before_after_xml(expression_factory, constituents, ratios,
                                             tmp_path):
    db = Database()
    components = [array[0] for array in constituents]
    db.elements.update(components)
    db.species.update(v.Species(name) for name in components)
    db.add_phase("SYNTH", {}, ratios)
    db.add_phase_constituents("SYNTH", constituents)
    ordered = tuple(tuple(v.Species(name) for name in array) for array in constituents)
    models = {"two-state": {"expression": expression_factory("a+b*T+c*T*log(T)"),
                             "a": [15000.], "b": [-5.], "c": [-1.],
                             "symbols": ["WRONG"], "variable_values": [99.]}}
    before = deepcopy(models)
    upsert_db_param_from_models(db, models, "SYNTH", ordered)
    upsert_db_param_from_models(db, models, "SYNTH", ordered)
    path = tmp_path / "native.xml"
    db.to_file(path)
    for database in (db, Database(path)):
        records = database._parameters.all()
        assert len(records) == 1
        record = records[0]
        assert record["parameter_type"] == "GD"
        assert record["constituent_array"] == ordered
        for temp in (300., 1000., 9999.999):
            gap = float(record["parameter"].subs({v.T: temp}))
            assert gap == pytest.approx(15000.-5.*temp-temp*np.log(temp), rel=1e-12)
        assert float(record["parameter"].subs({v.T: 10000.})) == 0.
    assert models == before


@pytest.mark.parametrize("values,match", [({}, "Missing two-state parameter"),
                                        ({"a": [np.inf]}, "finite"),
                                        ({"a": []}, "nonempty sequence")])
def test_invalid_native_gap_does_not_insert_a_record(values, match):
    db = Database()
    with pytest.raises(ValueError, match=match):
        upsert_db_param_from_models(
            db, {"two-state": {"expression": "a", **values}}, "SYNTH", (("AL",),),
        )
    assert db._parameters.all() == []
