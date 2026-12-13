"""Write BBKING outputs and temporary electron-factor data."""

import json
import os
import shutil
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike, NDArray

from helpers.constants import hbar, out_dir, sectoyr, tolE
from helpers.integrand import decay_rate, half_life


def make_temp_dir() -> None:
    """Create the configured temporary output directory if it is absent.

    Returns
    -------
    None
        Existing directory contents are left unchanged.
    """
    os.makedirs(out_dir, exist_ok=True)


def remove_temp_dir() -> None:
    """Remove the configured temporary output directory, ignoring errors.

    Returns
    -------
    None
    """
    shutil.rmtree(out_dir, ignore_errors=True)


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

    output_file = os.path.join(out_dir, "energy_list.csv")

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
        energy = np.arange(tolE, Q + energy_bin_width, energy_bin_width, dtype=float)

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
        os.path.join(out_dir, "FnE.csv"),
        np.column_stack((energy, F, E)),
        delimiter=",",
        header="energy[MeV],F,E",
        comments="",
    )


def save_config(cnf: dict) -> None:
    """Write the resolved configuration as JSON."""
    output_path = Path(cnf["output_folder"]) / f"config_{cnf['project_name']}.json"

    with output_path.open("w", encoding="utf-8") as f:
        json.dump(
            cnf,
            f,
            indent=4,
            default=lambda value: (
                value.item() if isinstance(value, np.generic) else str(value)
            ),
        )


def save_scalars(cnf: dict, G: dict[str, float], H: dict[str, float]) -> None:
    """Write requested phase-space factors, decay rate, and half-life as JSON.

    The weak-magnetism correction is retained internally for calculating the
    rate, but is not emitted as a phase-space factor.
    """
    modes = set(cnf["output_mode"])
    rate = None
    if modes & {"T1/2", "Gamma"}:
        rate = decay_rate(
            G,
            gA=cnf["gA"],
            MGT=cnf["MGT1"],
            xi31=cnf.get("xi31", 0.0),
            xi51=cnf.get("xi51", 0.0),
            delta0=cnf.get("delta0", 1.0),
            delta2=cnf.get("delta2", 1.0),
            kappa_wm=cnf.get("kappa_wm", 0.0),
        )

    phase_space_factors = [
        {"order": f"G_{label}", "value_MeV": float(value)}
        for label, value in G.items()
        if label != "M"
    ]
    phase_space_factors.extend(
        {"order": f"H_{label}", "value_MeV": float(value)} for label, value in H.items()
    )

    decay_observables: dict[str, float] = {}
    if "Gamma" in modes:
        if rate is None:
            raise RuntimeError(
                "The decay rate was not calculated for the Gamma output."
            )
        decay_observables["decay_rate_yr_inv"] = float(rate / (hbar * sectoyr))
    if "T1/2" in modes:
        if rate is None:
            raise RuntimeError("The decay rate was not calculated for the T1/2 output.")
        decay_observables["half_life_yr"] = float(half_life(rate))

    scalars: dict[str, object] = {}
    if modes & {"PSFs", "ang_cor"}:
        scalars["phase_space_factors"] = phase_space_factors
    if decay_observables:
        scalars["decay_observables"] = decay_observables

    output_path = Path(cnf["output_folder"]) / f"scalars_{cnf['project_name']}.json"
    with output_path.open("w", encoding="utf-8") as f:
        json.dump(scalars, f, indent=4)


def save_spectrum(
    cnf: dict,
    Tee: np.ndarray,
    dGamma_dTee: np.ndarray,
    normalise: bool | None = None,
    G: dict[str, float] | None = None,
) -> None:
    """Write requested physical and normalized differential-rate spectra."""
    if "output_mode" in cnf:
        modes = set(cnf["output_mode"])
        write_physical = "dGamma/dTee" in modes
        write_normalised = "dGamma/dTee_normalised" in modes
    else:
        write_physical = True
        write_normalised = bool(normalise)

    if not write_physical and not write_normalised:
        return

    normalized_data = None
    if write_normalised:
        if G is None:
            raise ValueError(
                "G phase-space factors are required to normalize the spectrum."
            )
        normalized_data = normalised_spectrum(cnf, Tee, dGamma_dTee, G)

    output_folder = Path(cnf["output_folder"])
    if write_physical:
        output_path = output_folder / f"spectrum_{cnf['project_name']}.csv"
        np.savetxt(
            output_path,
            np.column_stack((Tee, dGamma_dTee)),
            delimiter=",",
            header="Tee_MeV,dGamma_dTee",
            comments="",
            fmt="%.18e",
        )
    if normalized_data is not None:
        normalized_path = (
            output_folder / f"spectrum_{cnf['project_name']}_normalised.csv"
        )
        np.savetxt(
            normalized_path,
            np.column_stack(normalized_data),
            delimiter=",",
            header="Tee_over_Q,dP_d(Tee_over_Q)",
            comments="",
            fmt="%.18e",
        )


def save_G_spectrum(
    cnf: dict,
    Tee: np.ndarray,
    spectra: dict[str, np.ndarray],
    G: dict[str, float] | None = None,
) -> None:
    """Write requested total and component differential G spectra."""
    modes = set(cnf["output_mode"])
    write_physical = "dG/dTee" in modes
    write_normalised = "dG/dTee_normalised" in modes
    if not write_physical and not write_normalised:
        return
    if "total" not in spectra:
        raise ValueError("The differential G spectrum must include its total.")

    total_G = None
    if write_normalised:
        if G is None:
            raise ValueError(
                "Integrated G factors are required to normalize the G spectrum."
            )
        total_G = decay_rate(
            G,
            gA=1.0,
            MGT=1.0,
            xi31=cnf.get("xi31", 0.0),
            xi51=cnf.get("xi51", 0.0),
            delta0=cnf.get("delta0", 1.0),
            delta2=cnf.get("delta2", 1.0),
            kappa_wm=cnf.get("kappa_wm", 0.0),
        ) / np.log(2.0)

    labels = [label for label in spectra if label not in {"total", "M"}]
    output_folder = Path(cnf["output_folder"])
    if write_physical:
        columns = [Tee, spectra["total"], *(spectra[label] for label in labels)]
        headers = ["Tee_MeV", "dG/dTee", *(f"dG_{label}/dTee" for label in labels)]
        output_path = output_folder / f"G_spectrum_{cnf['project_name']}.csv"
        np.savetxt(
            output_path,
            np.column_stack(columns),
            delimiter=",",
            header=",".join(headers),
            comments="",
            fmt="%.18e",
        )

    if total_G is not None:
        normalised_columns = [
            Tee / cnf["Q"],
            *(cnf["Q"] * spectra[key] / total_G for key in ("total", *labels)),
        ]
        normalised_headers = [
            "Tee_over_Q",
            "dG/dTee_normalised",
            *(f"dG_{label}/dTee_normalised" for label in labels),
        ]
        output_path = output_folder / f"G_spectrum_{cnf['project_name']}_normalised.csv"
        np.savetxt(
            output_path,
            np.column_stack(normalised_columns),
            delimiter=",",
            header=",".join(normalised_headers),
            comments="",
            fmt="%.18e",
        )


def normalised_spectrum(
    cnf: dict,
    Tee: np.ndarray,
    dGamma_dTee: np.ndarray,
    G: dict[str, float],
) -> tuple[np.ndarray, np.ndarray]:
    """Return normalized summed energy and its probability density."""
    total_rate = decay_rate(
        G,
        gA=cnf["gA"],
        MGT=cnf["MGT1"],
        xi31=cnf.get("xi31", 0.0),
        xi51=cnf.get("xi51", 0.0),
        delta0=cnf.get("delta0", 1.0),
        delta2=cnf.get("delta2", 1.0),
        kappa_wm=cnf.get("kappa_wm", 0.0),
    )
    Q = cnf["Q"]
    return Tee / Q, Q * dGamma_dTee / total_rate
