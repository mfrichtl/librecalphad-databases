from math import log, log1p
from pathlib import Path
import runpy

import numpy as np
import pytest
from scipy.optimize import minimize_scalar


SCRIPT = (Path(__file__).parents[1] / "librecalphad_databases" / "LC-steels_validation"
          / "FE" / "FE-fit-joint-vacancies.py")


@pytest.fixture(scope="module")
def trial():
    return runpy.run_path(str(SCRIPT))


@pytest.mark.parametrize("empty_constant,empty_slope", [(250000., 0.), (0., 2.)])
def test_fcc_relaxation_uses_fe_mole_basis_with_either_empty_convention(trial, empty_constant, empty_slope):
    t, enthalpy, entropy = 1600., 148000., 1.5
    r = trial["R"]
    model = trial["Vacancy"](enthalpy, entropy, empty_constant=empty_constant, empty_slope=empty_slope)
    relaxed = trial["vacancy_thermo"]({trial["FCC"]: model})[trial["FCC"]]
    x, properties = relaxed(t)

    def independent_g(y):
        empty = empty_constant + empty_slope * t
        formation = enthalpy - entropy * r * t
        return (empty * y / (1 - y) + y * (formation - empty)
                + r * t * (log1p(-y) + y * log(y) / (1 - y)))

    minimum = minimize_scalar(independent_g, method="bounded", bounds=(1e-10, 0.01),
                              options={"xatol": 1e-13})
    assert minimum.success
    assert x == pytest.approx(minimum.x, rel=1e-6)
    assert properties[0] == pytest.approx(minimum.fun, abs=1e-10)
    assert independent_g(0.9999) > 1e6
    _, minus = relaxed(t - 0.01)
    _, plus = relaxed(t + 0.01)
    assert properties[2] == pytest.approx((minus[0] - plus[0]) / 0.02, rel=1e-7)
    assert properties[3] == pytest.approx((plus[1] - minus[1]) / 0.02, rel=1e-7)


def test_joint_response_anchors_reference_and_handles_latent_heat_sign(trial):
    bcc, fcc, liquid = trial["PHASES"]
    coefficients = np.array([1.1, -0.3, 0.15, 0.75])
    seed = {phase: trial["v"].T for phase in (bcc, fcc, liquid)}
    host = trial["corrected_host"](seed, coefficients)
    changes = {phase: trial["compile_thermo"](host[phase] - seed[phase]) for phase in host}
    t = 1666.
    np.testing.assert_allclose(changes[bcc](trial["TREF"])[:3], 0, atol=1e-10)
    for phase in host:
        for prop in ("GM", "HM", "CPM"):
            column = trial["PROPS"].index(prop)
            assert trial["host_response"](phase, t, prop) @ coefficients == pytest.approx(changes[phase](t)[column])
    row = trial["Observation"]("dummy.json", 1, "synthetic", "gamma–delta", "HM", bcc, fcc,
                               t, 0, 1, 80, "training")
    assert dict(row.terms()) == {(bcc, t, "HM"): 1, (fcc, t, "HM"): -1}


def test_morris_drops_share_printed_alpha_reference_and_training_scope(trial):
    bcc, _, liquid = trial["PHASES"]

    class Records:
        def read(self, filename, *, disabled=False):
            if filename.endswith("table-3.json"):
                assert disabled
                return {"conditions": {"T": [1808]}, "values": [[[13800.]]]}
            phase = bcc if f"-{bcc}-" in filename else liquid
            return {
                "phases": [phase], "output": "DH", "bibtex": "MorrisFoersterSchultzZellars1966",
                "conditions": {"T": [1750 if phase == bcc else 1850], "P": 101325},
                "values": [[[60000.]]],
                "source": {"reference_phase": bcc, "reference_temperature_K": 298,
                           "basis": "enthalpy, J/mol Fe"},
            }

    delta, melt, fusion = trial["morris_observations"](Records())
    assert dict(delta.terms()) == {(bcc, 1750, "HM"): 1, (bcc, 298, "HM"): -1}
    assert dict(melt.terms()) == {(liquid, 1850, "HM"): 1, (bcc, 298, "HM"): -1}
    assert dict(fusion.terms()) == {(liquid, 1808, "HM"): 1, (bcc, 1808, "HM"): -1}
    assert len({row.source for row in (delta, melt, fusion)}) == 1
    for train_morris, expected in ((False, [False, False, False]), (True, [True, True, False])):
        assert [trial["is_training"](row, "pulse", train_morris=train_morris)
                for row in (delta, melt, fusion)] == expected
    liquid_response = sum(sign * trial["host_response"](*node) for node, sign in melt.terms())
    np.testing.assert_allclose(liquid_response, [0.0298075, 0, 0, 0])
