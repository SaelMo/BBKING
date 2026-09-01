import os
import shutil

import numpy as np

import helpers.constants as const


def make_temp_dir():
    """
    Goal:
        Create a temporary output directory for the current run.
    Input:
        None
    Output:
        None
    """
    os.makedirs(const.out_dir, exist_ok=True)


def remove_temp_dir():
    """
    Goal:
        Remove the temporary output directory for the current run.
    Input:
        None
    Output:
        None
    """
    shutil.rmtree(const.out_dir, ignore_errors=True)


def create_energy_list(
    custom_input: dict, Q: float, energy_bin_width: float
) -> np.ndarray:
    """
    Goal:

        Create the energy list for the current run and save it to
        the temporary output directory.

    Input:
        custom_input: Dictionary containing custom input files.
        Q: The maximum energy value.
        energy_bin_width: The width of each energy bin.

    Output:
        energy: NumPy array containing the energy values.

    """

    output_file = os.path.join(const.out_dir, "energy_list.csv")

    if "custom_energy" in custom_input:

        src = custom_input["custom_energy"]

        energy = np.loadtxt(src, delimiter=",", dtype=float)

        if energy.size == 0:
            raise ValueError(f"Custom energy list '{src}' is empty.")

        if not np.isclose(energy[-1], Q):
            raise ValueError(
                f"Final energy in custom energy list ({energy[-1]}) "
                f"does not match Q ({Q})."
            )

        shutil.copy2(src, output_file)

    else:

        energy = np.arange(
            const.tolE, Q + energy_bin_width, energy_bin_width, dtype=float
        )

        np.savetxt(output_file, energy, delimiter=",")

    return energy

def save_fne(energy, F, E):
    np.savetxt(
        os.path.join(const.out_dir, "FnE.csv"),
        np.column_stack((energy, F, E)),
        delimiter=",",
        header="energy[MeV],F,E",
        comments="",
    )