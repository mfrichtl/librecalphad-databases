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


@pytest.fixture(scope="module")
def fixed_energy():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(SCRIPT.parent))
        return runpy.run_path(str(SCRIPT.with_name("FE-fit-fixed-energy.py")))


def test_freezing_desai_shapes_retains_fixed_contributions(fixed_energy):
    base = np.array([45., 12., -1.])
    response = np.array([[0.8, 0, 0, 0, 0], [0, 1.1, 100., -166., 0], [0.03, 0, 0, 0, 1000.]])
    theta = np.array([-0.8, 0.65, 0.1, -0.2, 0.12])
    frozen, active = fixed_energy["freeze_shape"](base, response, theta[:2])
    np.testing.assert_allclose(frozen + active @ theta[2:], base + response @ theta)
    np.testing.assert_array_equal(active[0], 0.)
    np.testing.assert_array_equal(active[-1], [0., 0., 1000.])


def test_fixed_energy_rejects_changed_or_incomplete_parent(fixed_energy, tmp_path):
    verify = fixed_energy["verify_parent"]
    parent_data = tmp_path / "results.json"
    parent_data.write_text("{}")
    manifest = tmp_path / "manifest.json"
    digest = fixed_energy["joint"].digest
    manifest.write_text(f'{{"results.json": "{digest(parent_data)}"}}')
    assert verify(tmp_path) == {"results.json": digest(parent_data)}
    parent_data.write_text('{"changed": true}')
    with pytest.raises(ValueError, match="Invalid parent manifest entry: results.json"):
        verify(tmp_path)
    (tmp_path / ".incomplete").touch()
    with pytest.raises(ValueError, match="parent is incomplete"):
        verify(tmp_path)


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


def test_melt_constraint_matches_relaxed_delta_and_leaves_liquid_cp_unchanged(trial):
    bcc, fcc, liquid = trial["PHASES"]
    t = trial["v"].T
    t_melt = 1809.15
    seed = {bcc: 0.001 * t**2, fcc: 100 + t, liquid: 13000 - 7 * t + 0.002 * t**2}
    defect = {bcc: trial["Vacancy"](169000., 1.5)}
    original = trial["phases_thermo"](seed, defect)
    gap = original(bcc, t_melt)[0][0] - original(liquid, t_melt)[0][0]
    melt = trial["MeltConstraint"](t_melt, gap)
    coefficients = np.array([-0.6, 0.4, 0.2, 0.1, -0.85])
    h, s = melt.offsets(coefficients)
    host = trial["corrected_host"](seed, coefficients[:-1], h - s * t)
    corrected = trial["phases_thermo"](host, defect)
    assert h == pytest.approx(-850.)
    assert corrected(bcc, t_melt)[0][0] == pytest.approx(corrected(liquid, t_melt)[0][0], abs=1e-9)
    np.testing.assert_allclose(corrected(liquid, 1850.)[0][1:] - original(liquid, 1850.)[0][1:],
                               [h, s, 0], atol=1e-9)

    observation = trial["Observation"]
    rows = [
        observation("fixture", 1, "fixture", "delta–liquid", "GM", liquid, bcc,
                    t_melt, 0., 1., 3., "melting check"),
        observation("fixture", 2, "fixture", "liquid", "HM", liquid, None,
                    1850., 0., 1., 500., trial["MORRIS_DROP"], 298.),
        observation("fixture", 3, "fixture", "liquid", "CPM", liquid, None,
                    1860., 0., 1., 1.2, "liquid Cp plateau comparison"),
    ]
    original_matrix = np.array([sum(sign * trial["host_response"](*node) for node, sign in row.terms())
                                for row in rows])
    constant, matrix = melt.increments(rows, original_matrix)
    np.testing.assert_allclose(matrix[0], 0., atol=1e-12)
    np.testing.assert_allclose(matrix[:, -1], [0., 1000., 0.])
    independent = [sum(sign * (corrected(phase, temp)[0] - original(phase, temp)[0])[
                       trial["PROPS"].index(prop)] for (phase, temp, prop), sign in row.terms()) for row in rows]
    np.testing.assert_allclose(constant + matrix @ coefficients, independent, atol=1e-9)
    assert [trial["is_training"](row, "pulse", train_morris=False) for row in rows] == [False, False, False]


def test_levitation_drops_are_always_compared_to_solid_at_printed_reference(trial):
    bcc, _, liquid = trial["PHASES"]

    class Records:
        def read(self, filename, *, disabled=False):
            assert not disabled
            return {
                "phases": [liquid], "output": "HM", "bibtex": "Schaefers_1995_Enthalp-measure-underco",
                "conditions": {"T": [1650], "P": 101325}, "values": [[[65000.]]],
                "source": {"reference_phase": bcc, "reference_temperature_K": 298,
                           "basis": "enthalpy, J/mol Fe"},
            }

    row, = trial["series"](Records(), "fixture", trial["SCHAEFERS_SOURCE"], "liquid", "HM",
                           liquid, scale=500, role=trial["SCHAEFERS_DROP"])
    assert dict(row.terms()) == {(liquid, 1650., "HM"): 1, (bcc, 298., "HM"): -1}
    for source in trial["FOLDS"].values():
        assert not trial["is_training"](row, source, train_morris=True)


def test_ferrier_acquisition_keeps_methods_references_and_comparisons(trial):
    bcc, fcc, liquid = trial["PHASES"]

    class Records:
        def read(self, filename, *, disabled=False):
            assert disabled == (not filename.endswith("-figure.json"))
            excluded = filename.endswith("1937C.json")
            phases = [liquid] if excluded else filename.split("-")[2:-2]
            temperature = 2210.15 if excluded else {
                (bcc,): 1750.15, (liquid,): 1900.15,
                (fcc, bcc): 1665.15, (bcc, liquid): 1809.15,
            }[tuple(phases)]
            output = "DH" if len(phases) == 1 else "DH-" + "-".join(phases)
            return {
                "phases": phases, "output": output, "bibtex": "FerrierOlette1962Iron",
                "conditions": {"P": 2666.45, "T": [temperature]}, "values": [[[60000.]]],
                "source": {"basis": "enthalpy, J/mol Fe", "reference_phase": bcc,
                           "reference_temperature_K": 298.15,
                           "series_by_row": ["A" if phases == [bcc] else "B"]},
            }

    rows = trial["ferrier_observations"](Records())
    delta, melt, excluded, a4, fusion = rows
    assert {row.source for row in rows} == {trial["FERRIER_SOURCE"]}
    assert {row.pressure_Pa for row in rows} == {2666.45}
    assert [row.method for row in rows] == ["A", "B", "B", None, None]
    assert dict(delta.terms()) == {(bcc, 1750.15, "HM"): 1, (bcc, 298.15, "HM"): -1}
    assert dict(melt.terms()) == {(liquid, 1900.15, "HM"): 1, (bcc, 298.15, "HM"): -1}
    assert dict(excluded.terms()) == {(liquid, 2210.15, "HM"): 1, (bcc, 298.15, "HM"): -1}
    assert dict(a4.terms()) == {(bcc, 1665.15, "HM"): 1, (fcc, 1665.15, "HM"): -1}
    assert dict(fusion.terms()) == {(liquid, 1809.15, "HM"): 1, (bcc, 1809.15, "HM"): -1}
    assert [trial["is_training"](row, "pulse", train_morris=True) for row in rows] == [False] * 5
    assert [trial["is_training"](row, "pulse", train_ferrier=True)
            for row in rows] == [True, True, False, False, False]
    liquid_response = sum(sign * trial["host_response"](*node) for node, sign in melt.terms())
    np.testing.assert_array_equal(liquid_response, np.zeros(4))


def test_desai_selections_replace_only_a4_anchor_and_score_at_most_one_heat(trial):
    bcc, fcc, _ = trial["PHASES"]
    adopted, recommended, quoted, braun = (
        trial[name] for name in ("DESAI_T", "DESAI_HEAT", "SALE_HEAT", "BRAUN_PRIMARY")
    )

    class Records:
        def read(self, filename, *, disabled=False):
            assert disabled
            temperature = 1664 if filename == braun else 1667
            is_temperature = filename == adopted
            return {
                "output": "EVALUATED_TRANSFORMATION_T" if is_temperature else "DH-FCC_A1-BCC_A2",
                "phases": [fcc, bcc] if is_temperature else [bcc, fcc],
                "conditions": {"T": [temperature], "P": 101325, "X_FE": [1.0]},
                "values": [[[{adopted: 1667, recommended: 850, quoted: 765, braun: 850}[filename]]]],
                "bibtex": "braun_1965_spezifi-warme-von" if filename == braun else "Desai1986",
                "source": {"basis": "Adopted temperature on IPTS-68" if is_temperature else "J/mol Fe"},
            }

    row = trial["Observation"]
    rows = [
        row("benz-a3", 3, "Benz", "alpha–gamma", "GM", fcc, bcc, 1184.15, 0, 1, 3, "coexistence anchor"),
        row("benz-a4", 2, "Benz", "gamma–delta", "GM", bcc, fcc, 1665.15, 0, 1, 3, "coexistence anchor"),
        row("braun-legacy", 1, "Braun", "gamma–delta", "HM", bcc, fcc, 1667, 850, 1, 80,
            "archival transition comparison"),
        *trial["desai_observations"](Records()),
    ]
    for selection, expected in (
        ("parent", ["benz-a3", "benz-a4"]),
        ("temperature-only", ["benz-a3", adopted]),
        ("evaluated", ["benz-a3", adopted, recommended]),
        ("quoted-heat", ["benz-a3", adopted, quoted]),
    ):
        mask = [trial["joint_training"](r, "pulse", True, True, selection) for r in rows]
        assert [r.file for r, fit in zip(rows, mask, strict=True) if fit] == expected
        np.testing.assert_array_equal(trial["scales_for"](rows, mask), [3, 3, 80, 3, 80, 80, 80])
    assert dict(rows[-4].terms()) == {(bcc, 1667, "GM"): 1, (fcc, 1667, "GM"): -1}
    assert dict(rows[-2].terms()) == {(bcc, 1667, "HM"): 1, (fcc, 1667, "HM"): -1}
    assert rows[-1].temperature_K == 1664
