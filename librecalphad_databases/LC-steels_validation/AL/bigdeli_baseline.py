"""Evaluate the archived Bigdeli et al. (2019) FCC comparison at 1 bar."""

import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np


GAS_CONSTANT = 8.3145  # J/(mol K), matching the pycalphad reference calculation.


def evaluate_bigdeli_fcc(
    record_path: Path, temperatures: list[float] | np.ndarray,
) -> dict[str, np.ndarray]:
    """Use the supplementary coefficients; return molar G, H, S and Cp in SI."""
    record = json.loads(record_path.read_text(encoding="utf-8"))
    if (
        record.get("bibtex") != "BigdeliEtAl2019Al"
        or record.get("output") != "GIBBS_MODEL_EINSTEIN_TEMPERATURE"
        or record.get("phases") != ["FCC_A1"]
        or record.get("components") != ["AL"]
        or record["conditions"]["P"] != 100000
    ):
        raise ValueError("Expected an archived Bigdeli (2019) FCC Al comparison at 1 bar")
    model = record["source"]
    supplement = model["supplement"]
    temperature = np.asarray(temperatures, dtype=float)
    upper_bound = model["upper_bound_K"]
    if (
        temperature.ndim != 1
        or temperature.size == 0
        or not np.all((temperature > 0) & (temperature < upper_bound))
    ):
        raise ValueError(f"Provide a nonempty array of temperatures with 0 < T < {upper_bound} K")

    theta = record["values"][0][0][0]
    # Above x=1000 the Einstein thermal terms underflow even after multiplying by x**2.
    x = theta / np.maximum(temperature, theta / 1000)
    q = np.exp(-x)
    log_factor = np.log1p(-q)
    occupation = q / (1 - q)
    gibbs = 1.5 * GAS_CONSTANT * theta + 3 * GAS_CONSTANT * temperature * log_factor
    enthalpy = 1.5 * GAS_CONSTANT * theta + 3 * GAS_CONSTANT * theta * occupation
    entropy = 3 * GAS_CONSTANT * (x * occupation - log_factor)
    heat_capacity = 3 * GAS_CONSTANT * x**2 * occupation / (1 - q)

    lower = temperature < model["breakpoint_K"]
    for mask, branch in [(lower, supplement["lower"]), (~lower, supplement["upper"])]:
        t = temperature[mask]
        for power, coefficient in branch["powers"].items():
            n = int(power)
            term = coefficient * t**n
            gibbs[mask] += term
            enthalpy[mask] += (1 - n) * term
            if n not in (0, 1):
                entropy[mask] -= n * coefficient * t ** (n - 1)
                heat_capacity[mask] -= n * (n - 1) * coefficient * t ** (n - 1)

        linear = sum(branch.get("linear", []))
        t_log_t = branch.get("t_log_t", 0)
        log_t = np.log(t)
        gibbs[mask] += t * (linear + t_log_t * log_t)
        enthalpy[mask] -= t_log_t * t
        entropy[mask] -= linear + t_log_t * (1 + log_t)
        heat_capacity[mask] -= t_log_t

    return {
        "temperature_K": temperature,
        "branch": np.where(lower, "lower", "upper"),
        "analytic_extension": temperature < supplement["function_and_theta_lower_K"],
        "GM_J_per_mol": gibbs,
        "HM_J_per_mol": enthalpy,
        "SM_J_per_mol_K": entropy,
        "CPM_J_per_mol_K": heat_capacity,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path, help="Bigdeli Table 2 or Table 1 dataset JSON")
    parser.add_argument("temperature", type=float, nargs="+", help="temperatures in K")
    args = parser.parse_args()
    try:
        result = evaluate_bigdeli_fcc(args.record, args.temperature)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    writer = csv.writer(sys.stdout)
    writer.writerow(result)
    writer.writerows(zip(*result.values(), strict=True))


if __name__ == "__main__":
    main()
