"""Serialization and plotting helpers for BBKING calculation outputs."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import AutoMinorLocator

from helpers.constants import hbar, sectoyr
from helpers.integrand import decay_rate, half_life

plt.rcParams.update(
    {
        "text.usetex": True,
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman"],
        "mathtext.fontset": "cm",
    }
)


def save_config(cnf: dict) -> None:
    """
    Write the resolved run configuration to JSON.

    Parameters
    ----------
    cnf : dict
        Validated and calculation-ready configuration.

    Notes
    -----
    Writes ``config_<project_name>.json`` directly under ``output_folder``.
    NumPy scalar values are converted to their Python scalar equivalents.
    """

    output_path = Path(cnf["output_folder"]) / f"config_{cnf['project_name']}.json"

    with output_path.open("w", encoding="utf-8") as f:
        json.dump(
            cnf,
            f,
            indent=4,
            default=lambda value: value.item() if isinstance(value, np.generic) else str(value),
        )


def save_scalars(
    cnf: dict,
    G: dict[str, float],
    H: dict[str, float],
) -> None:
    """
    Write all scalar outputs to a JSON file.

    Parameters
    ----------
    cnf : dict
        Validated BBKING configuration dictionary.
    G : dict[str, float]
        Energy phase-space factors.
    H : dict[str, float]
        Angular-correlation phase-space factors. May be empty.

    Notes
    -----
    Writes ``scalars_<project_name>.json`` directly under ``output_folder``.
    Phase-space factors are stored in ``value_MeV_inv`` fields; the decay
    rate and half-life are reported in inverse years and years, respectively.
    """
    rate = decay_rate(
        G,
        gA=cnf["gA"],
        MGT=cnf["MGT1"],
        xi31=cnf["xi31"],
        xi51=cnf["xi51"],
        delta0=cnf["delta0"],
        delta2=cnf["delta2"],
        kappa_wm=cnf["kappa_wm"],
    )

    phase_space_factors = [
        {
            "order": f"G_{label}",
            "value_MeV_inv": float(cnf["kappa_wm"] * value if label == "M" else value),
        }
        for label, value in G.items()
    ]

    phase_space_factors.extend(
        {
            "order": f"H_{label}",
            "value_MeV_inv": float(value),
        }
        for label, value in H.items()
    )

    scalars = {
        "phase_space_factors": phase_space_factors,
        "decay_observables": {
            "decay_rate_yr_inv": float(rate / (hbar * sectoyr)),
            "half_life_yr": float(half_life(rate)),
        },
    }

    output_path = Path(cnf["output_folder"]) / f"scalars_{cnf['project_name']}.json"

    with output_path.open("w", encoding="utf-8") as f:
        json.dump(scalars, f, indent=4)


def save_spectrum(
    cnf: dict,
    Tee: np.ndarray,
    dGamma_dTee: np.ndarray,
    normalise: bool = False,
    G: dict[str, float] | None = None,
) -> None:
    """Write the physical spectrum and, optionally, its normalized form.

    Parameters
    ----------
    cnf : dict
        Validated configuration providing ``output_folder`` and
        ``project_name`` and ``Q``.
    Tee : numpy.ndarray
        Summed-electron kinetic energy in MeV.
    dGamma_dTee : numpy.ndarray
        Differential decay rate per MeV in natural units.
    normalise : bool, default=False
        If true, also write a unit-normalized spectrum against ``Tee / Q``.
    G : dict[str, float], optional
        Energy-spectrum phase-space factors. Required when ``normalise`` is
        true; they are used to calculate the total decay rate consistently
        with :func:`plot_spectrum`.

    Notes
    -----
    Writes ``spectrum_<project_name>.csv`` with columns ``Tee_MeV`` and
    ``dGamma_dTee``. When ``normalise`` is true, also writes
    ``spectrum_<project_name>_normalised.csv`` with columns
    ``Tee_over_Q`` and ``dP_d(Tee_over_Q)``. The normalized ordinate is
    ``Q * dGamma_dTee / Gamma`` and is dimensionless.
    """
    normalized_data = None
    if normalise:
        if G is None:
            raise ValueError("G phase-space factors are required to normalize the spectrum.")
        normalized_data = _normalised_spectrum(cnf, Tee, dGamma_dTee, G)

    output_folder = Path(cnf["output_folder"])
    output_path = output_folder / f"spectrum_{cnf['project_name']}.csv"
    data = np.column_stack((Tee, dGamma_dTee))
    np.savetxt(
        output_path,
        data,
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


def _normalised_spectrum(
    cnf: dict,
    Tee: np.ndarray,
    dGamma_dTee: np.ndarray,
    G: dict[str, float],
) -> tuple[np.ndarray, np.ndarray]:
    """Return the summed-energy coordinate and density normalized to unit area."""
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


def plot_spectrum(
    cnf: dict,
    Tee: np.ndarray,
    dGamma_dTee: np.ndarray,
    G: dict[str, float],
    normalise: bool = False,
) -> None:
    """
    Plot the summed-electron two-neutrino double-beta-decay spectrum.

    Parameters
    ----------
    cnf : dict
        Calculation configuration containing ``output_folder``, ``project_name``,
        and ``Q``; normalized plots also require the nuclear inputs used by
        :func:`helpers.integrand.decay_rate`.
    Tee : numpy.ndarray
        Summed-electron kinetic energy in MeV.
    dGamma_dTee : numpy.ndarray
        Differential decay rate per MeV in natural units.
    G : dict[str, float]
        Energy-spectrum phase-space factors. Used to normalize the spectrum
        when ``normalise`` is true.
    normalise : bool, default=False
        If true, plot the unit-normalized spectrum against ``Tee / Q``.
        Otherwise, convert the rate to inverse years.

    Notes
    -----
    Saves a PDF below ``output_folder/plots/`` and displays the figure using
    Matplotlib. The ``plots`` subdirectory must already exist.
    """

    if normalise:
        x_values, y_values = _normalised_spectrum(cnf, Tee, dGamma_dTee, G)
        x_label = (
            r"Normalised summed kinetic energy "
            r"$\hat{T}_{ee}=T_{ee}/Q$ [-]"
        )

        y_label = (
            r"Normalised decay rate "
            r"$\mathrm{d}\Gamma/\mathrm{d}\hat{T}_{ee}$ [-]"
        )
        x_limits = (0.0, 1.0)
        legend_label = r"Normalised spectrum"
        filename_suffix = "normalised_spectrum"

    else:
        x_values = Tee
        y_values = dGamma_dTee / (hbar * sectoyr)

        x_label = r"Summed electron kinetic energy $T_{ee}$ [MeV]"
        y_label = (
            r"$\mathrm{d}\Gamma/\mathrm{d}T_{ee}$ "
            r"[yr$^{-1}$ MeV$^{-1}$]"
        )
        x_limits = (0.0, cnf["Q"])
        legend_label = r"$\mathrm{d}\Gamma/\mathrm{d}T_{ee}$"
        filename_suffix = "dGamma_dTee"

    # =========================================================================
    # Figure and spectrum
    # =========================================================================

    fig, ax = plt.subplots(
        figsize=(7.2, 4.8),
        constrained_layout=True,
    )

    ax.plot(
        x_values,
        y_values,
        color="tab:blue",
        linewidth=2.2,
        label=legend_label,
    )

    ax.set(
        xlabel=x_label,
        ylabel=y_label,
        xlim=x_limits,
    )

    if not normalise:
        ax.ticklabel_format(
            axis="y",
            style="sci",
            scilimits=(0, 0),
            useMathText=True,
        )

    ax.tick_params(
        axis="both",
        which="both",
        direction="in",
        top=True,
        right=True,
    )

    ax.tick_params(
        axis="both",
        which="major",
        length=6,
        width=1.0,
    )

    ax.tick_params(
        axis="both",
        which="minor",
        length=3,
        width=0.8,
    )

    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())

    for spine in ax.spines.values():
        spine.set_linewidth(1.0)

    ax.grid(
        which="major",
        alpha=0.25,
        linewidth=0.7,
    )

    ax.legend(
        loc="best",
        frameon=False,
    )

    fig.suptitle(
        r"Two-neutrino double-beta decay: summed-electron spectrum",
        fontsize=13,
    )

    plots_directory = Path(cnf["output_folder"]) / "plots"
    plots_directory.mkdir(parents=True, exist_ok=True)
    output_path = plots_directory / f"{cnf['project_name']}_{filename_suffix}.pdf"
    fig.savefig(output_path, bbox_inches="tight")
    try:
        plt.show()
    finally:
        plt.close(fig)


def plot_Teehat() -> None:
    """Reserved placeholder for a normalized summed-energy plot; returns None."""
    return None


def plot_kappa_heatmap() -> None:
    """Reserved placeholder for an angular-correlation heatmap; returns None."""
    return None


def plot_customV() -> None:
    """Reserved placeholder for a custom-potential plot; returns None."""
    return None
