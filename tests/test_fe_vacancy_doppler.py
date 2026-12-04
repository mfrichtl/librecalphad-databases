from pathlib import Path
import runpy

import numpy as np
from scipy.special import expit


SCRIPT = (
    Path(__file__).parents[1] / "librecalphad_databases" / "LC-steels_validation"
    / "FE" / "FE-check-vacancy-doppler.py"
)


def test_detector_response_recovers_shape_without_using_holdout():
    fit = runpy.run_path(str(SCRIPT))["fit_response"]
    log_relative_x = np.array([-6.1, -4.7, -3.6, -2.7, -1.6, 2.0, 2.2])
    training = np.array([True, True, True, True, True, False, False])
    clean = 0.26 - 0.034 * expit(0.6 + log_relative_x)
    observed = clean.copy()
    observed[~training] += 0.01

    prediction, params, at_bound = fit(log_relative_x, observed, training)

    np.testing.assert_allclose(prediction, clean, atol=1e-9, rtol=0)
    assert not at_bound
    np.testing.assert_allclose(
        [params["W_nt"], params["W_t"], params["log_odds_at_pivot"]],
        [0.26, 0.226, 0.6],
        atol=1e-6,
        rtol=0,
    )
    constant, _, _ = fit(None, observed, training)
    np.testing.assert_array_equal(constant, np.full(clean.shape, clean[training].mean()))
