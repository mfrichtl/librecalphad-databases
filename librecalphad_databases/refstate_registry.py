"""Legacy registry writer for explicit assessment workflows."""

import json
import os

import numpy as np

from libreCalphad.atomic_io import write_json_atomic


def upsert_custom_refstate_json(
    refstate_file, element, Cp_fits, phase=None, model_dict=None
):
    if os.path.exists(refstate_file):
        with open(refstate_file, "r") as f:
            custom_refstate = json.load(f)
    else:
        custom_refstate = {}

    if phase is not None:
        element_key = f"{element}-{phase}"
    else:
        element_key = element

    # Need to update the functions used to create the reference state
    if not isinstance(Cp_fits, np.float64):
        custom_refstate[element_key] = {
            "Cp_fits.x": Cp_fits.x.tolist(),
            "Cp_fits.RSE": float(Cp_fits.fun),
        }
    else:
        custom_refstate[element_key] = {"Cp_fits.x": None, "Cp_fits.RSE": Cp_fits}
    if model_dict is not None:
        for key, value in model_dict.items():
            if key in ["symbolic", "two-state"]:
                for key1, value1 in value.items():
                    if key1 == "expression":
                        value[key1] = str(value1)

            custom_refstate[element_key][key] = value
    write_json_atomic(refstate_file, custom_refstate, indent=True)
    return True
