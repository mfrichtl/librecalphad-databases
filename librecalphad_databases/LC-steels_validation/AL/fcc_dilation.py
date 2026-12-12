"""Fixed near-ambient thermoelastic inputs for the detached FCC Al Cp fit."""

from pathlib import Path
import json

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
import sympy as sp

from fcc_volume import MODEL_RECORD, read_coefficients, volume_and_expansivity


LOW, HIGH = 7.152, 933.25
AL = Path("datasets/1-unary/Al")
EXPANSION = AL / "volume/AL-ALPHA_LINEAR-FCC_A1-KroegerSwenson1977-table-III.json"
LU = AL / "volume" / MODEL_RECORD
KAMM = AL / "elasticity/AL-BULK_MODULUS_ADIABATIC-FCC_A1-KammAlers1964-table-I.json"
GERLICH = AL / "elasticity/AL-BULK_MODULUS_ADIABATIC-FCC_A1-GerlichFisher1969-table-2.json"
INPUTS = (EXPANSION, LU, KAMM, GERLICH)


def _read_table(path: Path, output: str, bibtex: str, units: str, ends: tuple[float, float]):
    record = json.loads(path.read_bytes())
    t = np.asarray(record["conditions"]["T"], dtype=float)
    values = np.asarray(record["values"], dtype=float)
    if (
        record["disabled"] is not True or record["output"] != output or record["bibtex"] != bibtex
        or record["phases"] != ["FCC_A1"] or record["components"] != ["AL", "VA"]
        or record["solver"]["sublattice_configurations"] != [["AL", "VA"]]
        or record["solver"]["sublattice_site_ratios"] != [1, 1]
        or record["source"]["units"] != units or record["conditions"]["P"] != 101325
        or t.ndim != 1 or t.size < 2 or (t[0], t[-1]) != ends
        or not np.all(np.isfinite(t)) or not np.all(np.diff(t) > 0)
        or values.shape != (1, len(t), 1) or not np.all(np.isfinite(values) & (values > 0))
    ):
        raise ValueError(f"Unexpected FCC Al thermoelastic source: {path}")
    return t, values[0, :, 0]


def _weight(t, lower, upper):
    x = (t-lower)/(upper-lower)
    return x*x*(3-2*x)


def _polynomial_expression(poly, argument):
    return sum(float(c)*argument**n for n, c in enumerate(poly.coef) if c)


class DilationInputs:
    """An SI input path with explicitly limited cold and hot continuations."""

    def __init__(self, source_root: Path):
        temperature, alpha_l = _read_table(
            source_root / EXPANSION, "ALPHA_LINEAR", "KroegerSwenson1977Expansion", "K^-1", (2, 320),
        )
        self.ks = PchipInterpolator(temperature, 3*alpha_l, extrapolate=False)
        self.ks_integral = self.ks.antiderivative()
        self.lu = read_coefficients(source_root / LU)
        self.kamm = _read_table(
            source_root / KAMM, "BULK_MODULUS_ADIABATIC", "KammAlers1964AlElasticity", "Pa", (0, 300),
        )
        self.gerlich = _read_table(
            source_root / GERLICH, "BULK_MODULUS_ADIABATIC", "GerlichFisher1969AlElasticity", "Pa", (293, 925),
        )
        if not np.array_equal(self.ks.x[self.ks.x >= 298.15], [300, 320]) or (
            self.kamm[0][1] != 20 or self.gerlich[0][-2] != 900
        ):
            raise ValueError("Unexpected thermal-expansion or modulus overlap knots")
        self.hot_slope = np.diff(self.gerlich[1][-2:])[0]/25
        self.anchor_volume = float(volume_and_expansivity(320, self.lu)[0])
        self.cold_volume = self.anchor_volume*np.exp(-self._blend_integral(298.15))
        self.knots = np.unique(np.r_[self.ks.x, self.kamm[0], self.gerlich[0], 298.15])

    def _blend_alpha(self, t):
        w = _weight(t, 298.15, 320)
        return (1-w)*self.ks(t) + w*volume_and_expansivity(t, self.lu)[1]

    def _blend_integral(self, t):
        return quad(self._blend_alpha, t, 320, points=[300], epsabs=1e-13)[0]

    def evaluate(self, temperatures, *, flat_cold=False, flat_hot=False):
        """Return V_m, alpha_V, B_S and D_S using numeric interpolation/quadrature."""
        t = np.asarray(temperatures, dtype=float)
        if not np.all((LOW <= t) & (t <= HIGH)):
            raise ValueError(f"FCC Al dilation requires {LOW} <= T <= {HIGH} K")
        volume = np.empty_like(t)
        alpha = np.empty_like(t)
        cold = t < 298.15
        blend = (298.15 <= t) & (t < 320)
        hot = t >= 320
        alpha[cold] = self.ks(t[cold])
        volume[cold] = self.cold_volume*np.exp(self.ks_integral(t[cold])-self.ks_integral(298.15))
        alpha[blend] = self._blend_alpha(t[blend])
        volume[blend] = self.anchor_volume*np.exp(-np.array([self._blend_integral(x) for x in t[blend]]))
        volume[hot], alpha[hot] = volume_and_expansivity(t[hot], self.lu)

        offset = int(flat_cold)
        ka = np.interp(t, self.kamm[0][offset:], self.kamm[1][offset:])
        gf = np.interp(t, *self.gerlich)
        if not flat_hot:
            gf += self.hot_slope*np.maximum(t-925, 0)
        w = _weight(np.clip(t, 293, 300), 293, 300)
        modulus = (1-w)*ka + w*gf
        return volume, alpha, modulus, t*volume*modulus*alpha**2

    def _symbolic_expansion(self, t):
        # Integrate the same joined alpha used by the independent numeric evaluator.
        # In the overlap, integrate the PCHIP product in its local coordinates
        # and integrate w*A'(T) separately (including the 1/T and log terms).
        a, b, c, d = (sp.Rational(str(self.lu[k])) for k in ("a", "b", "c", "d"))
        lu_exponent = a*t + b*t**2/2 + c*t**3/3 - d/t
        lu_alpha = lu_exponent.diff(t)
        w = _weight(t, sp.Rational("298.15"), 320)
        lu_weighted = sp.expand(w*lu_alpha)
        lu_primitive = sp.integrate(lu_weighted, t)
        alpha = [(lu_alpha, True)]
        volume = [(self.lu["V0"]*sp.exp(lu_exponent), True)]
        log_v_at_upper = np.log(self.anchor_volume)
        for index in reversed(range(len(self.ks.x)-1)):
            knot, right = self.ks.x[index:index+2]
            u = t - float(knot)
            poly = Polynomial(self.ks.c[:, index][::-1])
            if right > 298.15:
                lower = max(knot, 298.15)
                weight = _weight(Polynomial([knot, 1]), 298.15, 320)
                weighted_poly = (1-weight)*poly
                primitive = _polynomial_expression(weighted_poly.integ(), u) + lu_primitive
                derivative = _polynomial_expression(weighted_poly, u) + lu_weighted
                log_v = log_v_at_upper + primitive - primitive.subs(t, right)
                alpha.insert(0, (derivative, t < right))
                volume.insert(0, (sp.exp(log_v), t < right))
                log_v_at_upper = float(log_v.subs(t, lower))
                right = lower
            if right > knot:
                primitive = _polynomial_expression(poly.integ(), u)
                log_v = log_v_at_upper + primitive - primitive.subs(t, right)
                alpha.insert(0, (_polynomial_expression(poly, u), t < right))
                volume.insert(0, (sp.exp(log_v), t < right))
                log_v_at_upper = float(log_v.subs(t, knot))
        return sp.Piecewise(*volume), sp.Piecewise(*alpha)

    def _symbolic_modulus(self, t):
        def lines(temperatures, values):
            return [
                (float(y) + float(slope)*(t-float(x)), t < float(upper))
                for x, upper, y, slope in zip(
                    temperatures[:-1], temperatures[1:], values[:-1],
                    np.diff(values)/np.diff(temperatures), strict=True,
                )
            ]

        cold = lines(*self.kamm)
        hot = lines(*self.gerlich)
        w = _weight(t, 293, 300)
        overlap = ((1-w)*cold[-1][0] + w*hot[0][0], t < 300)
        return sp.Piecewise(
            *cold[:-1], (cold[-1][0], t < 293), overlap, *hot[1:-1], (hot[-1][0], True),
        )

    def symbolic_scale(self, t):
        """Return the fitter's exact branchwise T V_m B_S alpha_V² expression."""
        volume, alpha = self._symbolic_expansion(t)
        return t*volume*self._symbolic_modulus(t)*alpha**2


def acoustic_and_einstein(t, terms, gas_constant):
    """Return the undilated capacity and its enthalpy primitive (no zero-point term)."""
    t = np.asarray(t, dtype=float)
    a, theta, w, gamma = (terms[k] for k in ("theta_A", "theta_E", "w", "gamma_e"))
    x = theta/t
    exp_x = np.exp(-x)
    denom = -np.expm1(-x)
    s = np.hypot(t, a)
    cv = 3*gas_constant*(w*(t/s)**3 + (1-w)*x*x*exp_x/denom**2) + gamma*t
    h = 3*gas_constant*(w*(t*t/(s+a))**2/s + (1-w)*theta*exp_x/denom) + gamma*t*t/2
    return cv, h


def dilation_increment(cv, scale):
    """Positive Cp−Cv root, evaluated without subtractive cancellation."""
    return 2*scale/(1+np.sqrt(1+4*scale/cv))
