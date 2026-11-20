"""Serialize BBKING results and plot the summed-electron spectrum."""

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
    """Write the resolved configuration as JSON.

    Parameters
    ----------
    cnf : dict
        Configuration to serialize.

    Returns
    -------
    None

    Notes
    -----
    Writes ``config_.json`` under ``output_folder``. NumPy
    scalar values are converted to Python scalars; other non-JSON values are
    serialized using ``str``.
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
    """Write phase-space factors, decay rate, and half-life as JSON.

    Parameters
    ----------
    cnf : dict
        Calculation configuration, including nuclear parameters and output
        directory.
    G : dict[str, float]
        Energy-spectrum phase-space integrals keyed by expansion label.
    H : dict[str, float]
        Angular-correlation phase-space integrals; may be empty.

    Returns
    -------
    None

    Notes
    -----
    Writes ``scalars_.json`` under ``output_folder``. The JSON
    separates phase-space-factor records from decay observables. The stored
    weak-magnetism record is ``kappa_wm * G["M"]``; other G values and all H
    values are written as supplied. Decay rate and half-life are converted
    to yr^-1 and years, respectively. The field name ``value_MeV_inv`` is
    retained by the current output format.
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
    """Write the physical summed-energy spectrum and optionally its normalized form.

    Parameters
    ----------
    cnf : dict
        Configuration providing ``output_folder``, ``project_name``, and
        ``Q``; normalization also uses nuclear parameters.
    Tee : numpy.ndarray
        Summed-electron kinetic energies in MeV.
    dGamma_dTee : numpy.ndarray
        Differential decay rate per MeV in natural units.
    normalise : bool, default=False
        If true, also write the unit-area spectrum against ``Tee / Q``.
    G : dict[str, float], optional
        G phase-space factors required when ``normalise`` is true.

    Returns
    -------
    None

    Raises
    ------
    ValueError
        If normalization is requested without G factors.

    Notes
    -----
    Writes ``spectrum_.csv`` with ``Tee_MeV`` and
    ``dGamma_dTee`` columns. If normalized, also writes
    ``spectrum__normalised.csv`` with ``Tee_over_Q`` and
    ``dP_d(Tee_over_Q)`` columns. The normalized ordinate is
    ``Q * dGamma_dTee / Gamma``.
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
        normalized_path = output_folder / f"spectrum_{cnf['project_name']}_normalised.csv"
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
    """Return the normalized summed-energy coordinate and probability density.

    Parameters
    ----------
    cnf : dict
        Configuration containing Q and the nuclear inputs used by
        :func:`helpers.integrand.decay_rate`.
    Tee : numpy.ndarray
        Summed-electron kinetic energies in MeV.
    dGamma_dTee : numpy.ndarray
        Differential rate per MeV in natural units.
    G : dict[str, float]
        Energy-spectrum phase-space factors.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray]
        ``(Tee / Q, Q * dGamma_dTee / Gamma)``. The second array is a density
        with respect to ``Tee / Q`` and is dimensionless.
    """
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
