"""Verify the pinned transfer in effective energies after XML reload."""

import numpy as np
from pycalphad import Database, Model, Workspace, variables as v
from symengine import Lambdify


TEMPERATURES = np.array([199.99, 200.01, 298.15, 630., 900., 1042.28, 1042.30,
                         1183.56, 1423.65, 1666.30, 1750., 1809.15, 2200., 2673.15])


def properties(g):
    slope = g.diff(v.T)
    return Lambdify([v.T], [g, g-v.T*slope, -slope, -v.T*slope.diff(v.T)], cse=True)(TEMPERATURES)


def occupied(db, phase, element="FE"):
    model = Model(db, [element, "VA"], phase)
    values = {s: int(s.species.name == element if s.sublattice_index == 0 else s.species.name == "VA")
              for s in model.site_fractions}
    if phase == "LIQUID":
        values = dict.fromkeys(model.site_fractions, 1)
    return model.GM.xreplace(values)


def verify(control, donor, export, shift_h, shift_s):
    old, source, new = (Database(str(p)) for p in (control, donor, export))
    evidence = {}

    def compare(name, actual, expected, tolerance=2e-7):
        assert np.isfinite(actual).all() and np.isfinite(expected).all(), name
        np.testing.assert_allclose(actual, expected, atol=tolerance, rtol=0, err_msg=name)
        evidence[name] = np.max(abs(actual-expected), axis=0).tolist()

    for phase, ratio in (("BCC_A2", 3), ("FCC_A1", 1)):
        compare(f"{phase} occupied donor", properties(occupied(new, phase)), properties(occupied(source, phase)))
        host_delta = properties(occupied(new, phase)) - properties(occupied(old, phase))
        for x in (.0001, .01, .15, .28):
            y = x/(ratio*(1-x))
            values = {v.Y(phase, 0, "FE"): 1, v.Y(phase, 1, "C"): y, v.Y(phase, 1, "VA"): 1-y}
            a, b = (properties(Model(db, ["C", "FE", "VA"], phase).GM.xreplace(values)) for db in (old, new))
            compare(f"{phase} xC={x:g}", b-a, (1-x)*host_delta)
    liquid_delta = properties(occupied(new, "LIQUID") - occupied(old, "LIQUID"))
    expected = np.column_stack((shift_h-TEMPERATURES*shift_s, np.full(TEMPERATURES.shape, shift_h),
                                np.full(TEMPERATURES.shape, shift_s), np.zeros(TEMPERATURES.shape)))
    compare("pure Fe MQMG shift", liquid_delta, expected)
    compare("pure C liquid", properties(occupied(new, "LIQUID", "C")), properties(occupied(old, "LIQUID", "C")))
    for t, x in ((1423.65, .16), (1823.15, .08), (2200., .25)):
        conds = {v.T: t, v.P: 101325, v.N: 1, v.X("C"): x}
        a, b = (np.asarray(Workspace(db, ["FE", "C", "VA"], ["LIQUID"], conds).get("GM", "HM", "SM", "CPM"))
                for db in (old, new))
        compare(f"relaxed MQM {t:g} K xC={x:g}", (b-a)[None, :],
                ((1-x)*np.array([shift_h-t*shift_s, shift_h, shift_s, 0]))[None, :], tolerance=2e-5)
    return {"property_order": ["GM", "HM", "SM", "CPM"], "temperature_grid_K": TEMPERATURES.tolist(),
            "max_abs_errors": evidence}
