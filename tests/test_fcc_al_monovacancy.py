"""Thermodynamic and volume-derivative parity for the FCC Al vacancy sensitivity."""

from pathlib import Path

import numpy as np
import pytest


AL_REVIEW = (Path(__file__).resolve().parents[1] / "librecalphad_databases"
             / "LC-steels_validation" / "AL")


def test_monovacancy_derivatives_and_overlap(monkeypatch):
    monkeypatch.syspath_prepend(str(AL_REVIEW))
    from review_fcc_monovacancy import Monovacancies

    # Synthetic activation and volume inputs, on the same units/basis as the driver.
    h_f, s_f, eta = 61000., 6.8, 0.7
    r = 8.3145
    vacancy = Monovacancies(h_f, s_f/r, eta)
    t = np.array([300., 700., 850., 929.])
    x, dx, h, cp = vacancy.increments(t)
    np.testing.assert_allclose(x, np.exp(-(h_f-t*s_f)/(r*t)), rtol=1e-14)

    def bulk_volume(t):
        return 1e-5*np.exp(9e-5*(t-300))

    step = 0.01
    left = vacancy.increments(t-step)
    right = vacancy.increments(t+step)
    np.testing.assert_allclose(dx, (right[0]-left[0])/(2*step), rtol=1e-6)
    np.testing.assert_allclose(cp, (right[2]-left[2])/(2*step), rtol=1e-6)
    np.testing.assert_allclose(h, r*t*t*(right[0]-left[0])/(2*step), rtol=1e-6)
    host_volume, host_alpha = vacancy.host_volume_and_expansion(t, bulk_volume(t), 9e-5)
    np.testing.assert_allclose(host_volume*(1+eta*x), bulk_volume(t), rtol=1e-14)
    left_v, _ = vacancy.host_volume_and_expansion(t-step, bulk_volume(t-step), 9e-5)
    right_v, _ = vacancy.host_volume_and_expansion(t+step, bulk_volume(t+step), 9e-5)
    np.testing.assert_allclose(host_alpha, np.log(right_v/left_v)/(2*step), atol=1e-12)
    assert 0 < vacancy.increments(90.)[-1] < 1e-28
    with pytest.raises(ValueError, match="monovacancy review requires"):
        vacancy.increments([920., 934.])
