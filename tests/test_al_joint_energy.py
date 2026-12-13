"""Checks of the assessment's constrained offsets and gas pressure convention."""

from functools import partial
from pathlib import Path

import numpy as np
import pytest


AL = Path(__file__).resolve().parents[1] / "librecalphad_databases/LC-steels_validation/AL"


def test_liquid_offsets_keep_melting_exact_and_do_not_change_shape(monkeypatch):
    monkeypatch.syspath_prepend(str(AL))
    from fit_joint_energy import DROP_SCALE, R, liquid_offsets, liquid_shape, shifted

    liquid = partial(liquid_shape, theta=254., gamma=.0009, a=13398., b=R, c_term=-.16597)
    t = np.array([950., 1100., 1500.])
    targets = np.array([320., 480., 550.])
    observed = liquid(t)[1] + targets
    fusion_t, melting, scale = 933.25, 933.473, 100.

    def fcc(temp):
        return 30*(temp-298.15)-50*temp, 30*(temp-298.15)

    fusion = liquid(fusion_t)[1] - fcc(fusion_t)[1] + 120.
    for pinned in (False, True):
        offsets, objective = liquid_offsets(liquid, t, observed, fusion_t, fusion, scale, melting, fcc, pin_fusion=pinned)
        model = partial(shifted, shape=liquid, **offsets)
        assert model(melting)[0] == pytest.approx(fcc(melting)[0], abs=1e-9)
        enthalpy = model(t)[1]
        fusion_error = model(fusion_t)[1] - fcc(fusion_t)[1] - fusion
        np.testing.assert_array_equal(model(t)[3], liquid(t)[3])
        np.testing.assert_allclose(np.diff(enthalpy), np.diff(liquid(t)[1]))
        assert objective["fusion_term"] == pytest.approx((fusion_error / scale)**2)
        if pinned:
            assert fusion_error == pytest.approx(0., abs=1e-9)
        else:
            assert abs(fusion_error) > 0
            assert np.mean(enthalpy-observed)/DROP_SCALE**2 + fusion_error/scale**2 == pytest.approx(0., abs=1e-15)


def test_atomic_partial_pressure_enters_gibbs_once(monkeypatch):
    monkeypatch.syspath_prepend(str(AL))
    from fit_joint_energy import gas_shape

    t = np.array([298.15, 1000., 2700.])
    gas = partial(gas_shape, levels=np.array([0., 300., 5000.]),
                  degeneracy=np.array([2, 4, 2]), mass=4.48e-26)
    g1, h1, s1, cp1 = gas(t, 1e5)
    g2, h2, s2, cp2 = gas(t, 2e5)
    np.testing.assert_allclose(g2-g1, 8.3145*t*np.log(2), rtol=1e-13)
    np.testing.assert_allclose(s2-s1, -8.3145*np.log(2), rtol=1e-13)
    np.testing.assert_array_equal(h2, h1)
    np.testing.assert_array_equal(cp2, cp1)
