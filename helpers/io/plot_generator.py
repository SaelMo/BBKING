"""Generate BBKING plots."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import AutoMinorLocator

from helpers.constants import hbar, sectoyr
from helpers.io.output import normalised_spectrum


def plot_spectrum(
    cnf: dict,
    Tee: np.ndarray,
    dGamma_dTee: np.ndarray,
    G: dict[str, float],
    normalise: bool = False,
) -> None:
    """Plot and save the summed-electron 2νββ spectrum.

    Parameters
    ----------
    cnf : dict
        Configuration providing the output location, project name, Q value,
        and (for normalization) nuclear inputs.
    Tee : numpy.ndarray
        Summed-electron kinetic energies in MeV.
    dGamma_dTee : numpy.ndarray
        Differential rate per MeV in natural units.
    G : dict[str, float]
        Energy-spectrum phase-space factors used for normalization.
    normalise : bool, default=False
        If true, plot the unit-area density against ``Tee / Q``. Otherwise,
        plot the physical differential rate in yr^-1 MeV^-1.

    Returns
    -------
    None

    Notes
    -----
    Saves a PDF in ``output_folder/plots/`` (creating the directory if
    needed), displays the figure, and then closes it.
    """
    if normalise:
        x_values, y_values = normalised_spectrum(cnf, Tee, dGamma_dTee, G)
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

    fig, ax = plt.subplots(figsize=(7.2, 4.8), constrained_layout=True)
    ax.plot(
        x_values,
        y_values,
        color="tab:blue",
        linewidth=2.2,
        label=legend_label,
    )
    ax.set(xlabel=x_label, ylabel=y_label, xlim=x_limits)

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
    ax.tick_params(axis="both", which="major", length=6, width=1.0)
    ax.tick_params(axis="both", which="minor", length=3, width=0.8)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())

    for spine in ax.spines.values():
        spine.set_linewidth(1.0)

    ax.grid(which="major", alpha=0.25, linewidth=0.7)
    ax.legend(loc="best", frameon=False)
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
