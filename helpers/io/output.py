"""Creation and cleanup of temporary calculation data and energy-factor files."""

import os
import shutil

import numpy as np
from numpy.typing import ArrayLike, NDArray

import helpers.constants as const


def make_temp_dir() -> None:
    """
    Create the output directory for the current BBKING run.

    The directory path is obtained from ``helpers.constants.out_dir``. The
    function creates missing parent directories and leaves an existing
    directory and its contents unchanged.

    Returns
    -------
    None
    """
    os.makedirs(const.out_dir, exist_ok=True)


def remove_temp_dir() -> None:
    """
    Remove the output directory for the current BBKING run.

    Missing directories are ignored. Errors during removal are also ignored
    by the underlying ``shutil.rmtree`` call.

    Returns
    -------
    None
    """
    shutil.rmtree(const.out_dir, ignore_errors=True)


def create_energy_list(
    custom_input: dict, Q: float, energy_bin_width: float
) -> NDArray[np.float64]:
    """
    Create and save the electron-energy grid for the current run.

    If ``custom_input`` contains a ``"custom_energy"`` entry, the energy list
    is loaded from and copied from the corresponding CSV file. Otherwise, an
    evenly spaced grid is generated from ``const.tolE`` in steps of the
    specified bin width, stopping before ``Q + energy_bin_width``. If the
    step size does not land exactly on ``Q``, the final generated value may
    exceed ``Q`` by less than one bin width.

    Parameters
    ----------
    custom_input : dict
        Dictionary containing optional custom input-file paths. The
        ``"custom_energy"`` entry specifies a custom energy-list file.
    Q : float
        Maximum electron-energy value in MeV.
    energy_bin_width : float
        Width of the generated energy bins in MeV.

    Returns
    -------
    numpy.ndarray
        Electron-energy values in MeV.

    Raises
    ------
    ValueError
        If the custom energy list is empty or its final value does not match
        ``Q``.

    Notes
    -----
    The energy list is saved as ``energy_list.csv`` in the output directory
    specified by ``helpers.constants.out_dir``.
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
    """
    Save numerical electron factors to a CSV file.

    Parameters
    ----------
    energy : array-like
        Electron energies in MeV.
    F : array-like
        Numerical Fermi-function values.
    E : array-like
        Numerical electron-factor values.

    Returns
    -------
    None

    Notes
    -----
    The data are saved as ``FnE.csv`` in the output directory specified by
    ``helpers.constants.out_dir``. The columns are energy, ``F``, and ``E``.
    ``energy`` is expressed in MeV; ``F`` and ``E`` are dimensionless.
    """
    np.savetxt(
        os.path.join(const.out_dir, "FnE.csv"),
        np.column_stack((energy, F, E)),
        delimiter=",",
        header="energy[MeV],F,E",
        comments="",
    )
