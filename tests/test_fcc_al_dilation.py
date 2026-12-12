"""Branch parity for the fixed FCC Al dilation scale used by the fitter."""

import json
from pathlib import Path

import numpy as np
import pytest
import symengine as se
import sympy as sp


AL_REVIEW = (Path(__file__).resolve().parents[1] / "librecalphad_databases"
             / "LC-steels_validation" / "AL")


def test_fcc_al_dilation_joins_source_curves_and_matches_symbolic_fit(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(AL_REVIEW))
    from fcc_dilation import (
        EXPANSION, GERLICH, HIGH, KAMM, LOW, LU, DilationInputs,
        acoustic_and_einstein, dilation_increment,
    )

    def write(relative, content):
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(content))

    for relative, citation, output, units, t, values in (
        (EXPANSION, "KroegerSwenson1977Expansion", "ALPHA_LINEAR", "K^-1",
         [2, 100, 293.15, 300, 320], [2e-9, 11e-6, 22e-6, 23e-6, 24e-6]),
        (KAMM, "KammAlers1964AlElasticity", "BULK_MODULUS_ADIABATIC", "Pa",
         [0, 20, 280, 300], [79.4e9, 79.3e9, 76.5e9, 76.0e9]),
        (GERLICH, "GerlichFisher1969AlElasticity", "BULK_MODULUS_ADIABATIC", "Pa",
         [293, 300, 900, 925], [75.8e9, 75.7e9, 62.8e9, 62.1e9]),
    ):
        write(relative, {
            "disabled": True, "bibtex": citation, "output": output, "phases": ["FCC_A1"],
            "components": ["AL", "VA"], "conditions": {"P": 101325, "T": t},
            "solver": {"sublattice_configurations": [["AL", "VA"]], "sublattice_site_ratios": [1, 1]},
            "source": {"units": units}, "values": [[[x] for x in values]],
        })
    lu = {"V0": 9.8e-6, "a": 6.8e-5, "b": 2e-10, "c": 5.0e-11, "d": -.4}
    write(LU, {
        "phases": ["FCC_A1"], "components": ["AL"], "output": "VOLUME_MODEL_V0",
        "bibtex": "LuSellebySundman2005Volume", "conditions": {"P": 101325, "T": -1},
        "source": {"locator": "Table 1, row 2", "parameters_si": lu}, "values": [[[lu["V0"]]]],
    })
    inputs = DilationInputs(tmp_path)
    knots = np.array([20., 100., 280., 293., 293.15, 298.15, 300., 320., 900., 925.])
    grid = np.r_[LOW, 299., 311., HIGH, knots, np.nextafter(knots, 0), np.nextafter(knots, np.inf)]
    volume, alpha, bs, ds = inputs.evaluate(grid)
    symbolic = se.sympify(inputs.symbolic_scale(sp.Symbol("T")))
    np.testing.assert_allclose(
        [float(symbolic.subs(se.Symbol("T"), t)) for t in grid], ds, rtol=3e-11, atol=1e-14,
    )
    step = 0.001
    left = inputs.evaluate(knots-step)[0]
    right = inputs.evaluate(knots+step)[0]
    np.testing.assert_allclose(np.log(right/left)/(2*step), inputs.evaluate(knots)[1], atol=2e-12)
    assert inputs.evaluate(293)[2] == pytest.approx(76.175e9)
    assert inputs.evaluate(300)[2] == 75.7e9
    assert inputs.evaluate(320)[0] == pytest.approx(
        lu["V0"]*np.exp(lu["a"]*320 + lu["b"]*320**2/2 + lu["c"]*320**3/3-lu["d"]/320)
    )
    assert inputs.evaluate(LOW, flat_cold=True)[2] == 79.3e9
    assert inputs.evaluate(HIGH)[2] == pytest.approx(62.1e9-.7e9*(HIGH-925)/25)
    assert inputs.evaluate(HIGH, flat_hot=True)[2] == 62.1e9
    terms = {"theta_A": 80., "theta_E": 250., "w": .5, "gamma_e": .001}
    cv, _ = acoustic_and_einstein(grid, terms, 8.3145)
    delta = dilation_increment(cv, ds)
    cp = cv + delta
    np.testing.assert_allclose(cp*delta, cv*grid*volume*bs*alpha**2, rtol=1e-14)
    with pytest.raises(ValueError, match="dilation requires"):
        inputs.evaluate([LOW, HIGH+.01])
