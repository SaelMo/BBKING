"""Write temporary run data and electron-factor tables for BBKING."""

import os
import shutil

import numpy as np
from numpy.typing import ArrayLike, NDArray

import helpers.constants as const


def make_temp_dir() -> None:
    """Create the configured temporary output directory if it is absent.

    Returns
    -------
    None
        Existing directory contents are left unchanged.
    """
    os.makedirs(const.out_dir, exist_ok=True)


def remove_temp_dir() -> None:
    """Remove the configured temporary output directory, ignoring errors.

    Returns
    -------
    None
    """
    shutil.rmtree(const.out_dir, ignore_errors=True)


def create_energy_list(
    custom_input: dict, Q: float, energy_bin_width: float
) -> NDArray[np.float64]:
    """Load or generate the summed-electron kinetic-energy output grid.

    Parameters
    ----------
    custom_input : dict
        Custom input mapping. If it contains ``custom_energy``, that CSV file
        supplies the grid.
    Q : float
        Decay Q value in MeV.
    energy_bin_width : float
        Spacing in MeV used for a generated grid.

    Returns
    -------
    numpy.ndarray
        Energy values in MeV. A custom grid is loaded from the file; otherwise
        values are generated from ``tolE`` up to, but not including,
        ``Q + energy_bin_width``.

    Raises
    ------
    ValueError
        If a custom grid is empty or its final value is not close to ``Q``.

    Notes
    -----
    The selected grid is written to ``energy_list.csv`` in the configured
    temporary output directory. The function does not otherwise validate a
    custom grid's ordering or spacing.
    """

    output_file = os.path.join(const.out_dir, "energy_list.csv")

    if "custom_energy" in custom_input:
        src = custom_input["custom_energy"]

        energy = np.loadtxt(src, delimiter=",", dtype=float)

        if energy.size == 0:
            raise ValueError(f"Custom energy list '{src}' is empty.")

        if not np.isclose(energy[-1], Q):
            raise ValueError(
                f"Final energy in custom energy list ({energy[-1]}) does not match Q ({Q})."
            )

        shutil.copy2(src, output_file)

    else:
        energy = np.arange(const.tolE, Q + energy_bin_width, energy_bin_width, dtype=float)

        np.savetxt(output_file, energy, delimiter=",")

    return energy


def save_fne(energy: ArrayLike, F: ArrayLike, E: ArrayLike) -> None:
    """Save electron factors on their kinetic-energy grid.

    Parameters
    ----------
    energy : array-like
        Electron kinetic energies in MeV.
    F : array-like
        Charge-density electron factors.
    E : array-like
        Current-density electron factors.

    Returns
    -------
    None

    Notes
    -----
    Writes ``FnE.csv`` to the configured temporary output directory, with
    columns ``energy[MeV]``, ``F``, and ``E``. The factors are dimensionless.
    """
    np.savetxt(
        os.path.join(const.out_dir, "FnE.csv"),
        np.column_stack((energy, F, E)),
        delimiter=",",
        header="energy[MeV],F,E",
        comments="",
    )
