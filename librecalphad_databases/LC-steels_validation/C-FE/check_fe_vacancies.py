"""Check the provisional separable Fe-vacancy closure against native equilibrium."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from pycalphad import Database, Model, Workspace, calculate, variables as v
from scipy.optimize import brentq
from scipy.special import xlogy
from symengine import Lambdify


PHASES = {"BCC_A2": (3, "JVBCVAC", "JVBCINT"), "FCC_A1": (1, "JVFCVAC", "JVFCINT")}
COUPLING_PROBES = (-50000., 50000.)  # J/mol C, illustrative; not uncertainty limits.


def vacancy_correction(t, x, m, empty, interaction, interstitial, carbon_vacancy=0.):
    """Return yVA and ΔG per mol atoms, both at fixed total atom fraction xC."""
    rt = float(v.R) * t
    y0 = x / (m * (1-x))
    # At fixed x, yC = (1-u)y0 and occupied atoms/formula = (1-u)/(1-x).
    # The derivative of ΔG has the sign of this numerator. A nonpositive
    # coefficient of (1-u)**2 makes the numerator strictly increasing in u.
    coupling = interstitial*x*y0/m + x*carbon_vacancy
    if not (0 <= y0 < 1 and empty > 0 and (1-x)*interaction + coupling <= 0):
        raise ValueError("Outside the unique-minimum check for the separable closure")

    def numerator(log_u):
        occupied = -np.expm1(log_u)
        return ((1-x)*(empty + occupied**2*interaction + rt*(log_u + m*np.log1p(-occupied*y0)))
                + occupied**2*coupling)

    low = -2 - (empty + abs(interaction) + abs(coupling)/(1-x))/rt
    log_u = brentq(numerator, low, 0., xtol=1e-12)
    u = np.exp(log_u)
    w, y = 1-u, (1-u)*y0
    substitutional = (1-x)*(empty*u/w + u*interaction + rt*(np.log1p(-u) + u*log_u/w))

    def mixing(z):
        return xlogy(z, z) + xlogy(1-z, 1-z)

    interstitial_ideal = (1-x)*m*rt*(mixing(y)/w - mixing(y0))
    return float(u), float(substitutional + interstitial_ideal + coupling*u)


def check(pinned, relaxed):
    old, new = Database(str(pinned)), Database(str(relaxed))
    evidence = []
    for phase, (m, empty_id, interaction_id) in PHASES.items():
        model = Model(new, ["C", "FE", "VA"], phase)
        native_g = Lambdify([v.T, *model.site_fractions], [model.GM], cse=True)
        assert tuple(model.site_ratios) == (1, m)
        assert [{species.name for species in site} for site in model.constituents] == [
            {"FE", "VA"}, {"C", "VA"}
        ]
        # Probe the *same* exported model with u=0 before comparing minima.
        # This catches changed interstitial parameters and accidental Fe-host
        # terms even when vacancy formation is too dilute to expose them.
        x_grid = np.array([.0002, .002, .035, .16, .28])
        y = x_grid / (m*(1-x_grid))
        properties = ("GM", "HM", "SM", "CPM")
        states = {v.Y(phase, 0, "FE"): np.ones_like(y), v.Y(phase, 0, "VA"): np.zeros_like(y),
                  v.Y(phase, 1, "C"): y, v.Y(phase, 1, "VA"): 1-y}
        values = []
        for database in (old, new):
            probe = Model(database, ["C", "FE", "VA"], phase)
            points = np.column_stack([states[site] for site in probe.site_fractions])
            values.append([calculate(database, ["C", "FE", "VA"], phase, T=[900., 1350., 1750.], P=101325,
                                     model=probe, output=prop, points=points)[prop].values for prop in properties])
        for before, after in zip(*values, strict=True):
            np.testing.assert_allclose(before, after, atol=2e-7, rtol=0.)
        for t in (900., 1050., 1350., 1750., 1800.):
            for x in (0., .0002, .002, .035, .16, .28):
                comps = ["FE", "VA"] if x == 0 else ["C", "FE", "VA"]
                conds = {v.T: t, v.P: 101325, v.N: 1}
                if x:
                    conds[v.X("C")] = x
                empty = float(new.symbols[empty_id].subs({v.T: t}))
                interaction = float(new.symbols[interaction_id].subs({v.T: t}))
                interstitial = float(new.symbols["VFCL"]) if phase == "FCC_A1" else 0.
                u, correction = vacancy_correction(t, x, m, empty, interaction, interstitial)
                a, b = (Workspace(db, comps, [phase], conds) for db in (old, new))
                g_old = float(a.get("GM"))
                g_new = float(b.get("GM"))
                u_native = float(b.get(v.Y(phase, 0, "VA")))
                # The native equilibrium solver loses resolution in the
                # extremely dilute vacancy limit. Keep its discrepancy, and
                # separately evaluate the exported model at the analytic minimum.
                y0 = x / (m*(1-x))
                occ = 1-u
                site_values = {v.Y(phase, 0, "FE"): occ, v.Y(phase, 0, "VA"): u,
                               v.Y(phase, 1, "C"): occ*y0, v.Y(phase, 1, "VA"): 1-occ*y0}
                analytic_state = float(native_g([t, *[site_values[s] for s in model.site_fractions]])[0])
                site_values.update({v.Y(phase, 0, "FE"): 1., v.Y(phase, 0, "VA"): 0.,
                                    v.Y(phase, 1, "C"): y0, v.Y(phase, 1, "VA"): 1-y0})
                pinned_state = float(native_g([t, *[site_values[s] for s in model.site_fractions]])[0])
                label = f"{phase}, {t:g} K, xC={x:g}"
                np.testing.assert_allclose(analytic_state-pinned_state, correction, atol=2e-7, rtol=0, err_msg=label)
                if u >= 1e-6:
                    np.testing.assert_allclose(g_new-g_old, correction, atol=5e-5, rtol=0, err_msg=label)
                    np.testing.assert_allclose(u_native, u, atol=3e-10, rtol=3e-4, err_msg=label)
                sensitivity = []
                for coupling in COUPLING_PROBES:
                    y, delta = vacancy_correction(t, x, m, empty, interaction, interstitial, coupling)
                    sensitivity.append({"coupling_J_per_mol_C": coupling, "yVA": y, "delta_G_J_per_mol_atoms": delta})
                assert sensitivity[0]["yVA"] >= u >= sensitivity[1]["yVA"]
                evidence.append({"phase": phase, "T_K": t, "xC": x, "yVA": u, "native_yVA": u_native,
                                 "delta_G_J_per_mol_atoms": correction, "native_delta_G_J_per_mol_atoms": g_new-g_old,
                                 "export_delta_G_at_analytic_minimum_J_per_mol_atoms": analytic_state-pinned_state,
                                 "native_equilibrium_checked": u >= 1e-6, "sensitivity": sensitivity})
    return evidence


def compare_invariants(pinned, relaxed, review_dir):
    """Compare equilibrium shifts with identical condensed phase restrictions."""
    from review_bcc_curvature import digest, map_curves

    manifest = json.loads((review_dir / "manifest.json").read_text())
    if manifest["completion_status"] != "complete" or (review_dir / ".incomplete").exists():
        raise ValueError("Use a completed pinned baseline review")
    if digest(pinned) != manifest["files"]["Fe-C.xml"]["sha256"]:
        raise ValueError("Pinned XML differs from the archived review arm")
    archive = review_dir / "inputs/joint-008-bcc-curvature/inputs/joint-007-delta"
    sys.path.insert(0, str(archive))
    from evaluate_mqm import engines

    refit, assess, review = engines()
    result = {}
    for key, xml in (("pinned", pinned), ("relaxed", relaxed)):
        database = Database(str(xml))
        evidence = {name: map_curves(refit, database, phases)[1] for name, phases in assess.SCOPES.items()}
        result[key] = {"map_evidence": evidence, "invariants": review.identify_invariants(
            {name: record["invariants"] for name, record in evidence.items()})}
    shifts = {}
    for name, record in result["pinned"]["invariants"].items():
        other = result["relaxed"]["invariants"][name]
        shifts[name] = other["T"] - record["T"] if other is not None and record is not None else None
    return result | {"relaxed_minus_pinned_K": shifts}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned", type=Path, required=True)
    parser.add_argument("--relaxed", type=Path, required=True)
    parser.add_argument("--review", type=Path, help="Completed pinned baseline review for optional invariant replay")
    args = parser.parse_args()
    result = {"fixed_T_x_checks": check(args.pinned, args.relaxed)}
    if args.review:
        result.update(compare_invariants(args.pinned, args.relaxed, args.review.resolve()))
    print(json.dumps(result, indent=2, allow_nan=False))
