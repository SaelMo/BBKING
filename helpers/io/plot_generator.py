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
    """Write the resolved run configuration to a JSON file."""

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
    Output: ``<output_folder>/scalars_<project_name>.json``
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
) -> None:
    """Write the summed-electron differential decay spectrum to a CSV file."""

    output_path = Path(cnf["output_folder"]) / f"spectrum_{cnf['project_name']}.csv"

    data = np.column_stack((Tee, dGamma_dTee))

    np.savetxt(
        output_path,
        data,
        delimiter=",",
        header="Tee_MeV,dGamma_dTee",
        comments="",
        fmt="%.18e",
    )


def plot_spectrum(
    cnf: dict,
    Tee: np.ndarray,
    dGamma_dTee: np.ndarray,
    G: dict[str, float],
    normalise: bool = False,
) -> None:
    """Plot the summed-electron two-neutrino double-beta-decay spectrum."""

    if normalise:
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

        x_values = Tee / cnf["Q"]

        # (1 / Gamma) dGamma / d(Tee / Q)
        y_values = cnf["Q"] * dGamma_dTee / total_rate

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

    output_path = (
        Path(cnf["output_folder"]) / "plots" / f"{cnf['project_name']}_{filename_suffix}.pdf"
    )

    fig.savefig(
        output_path,
        bbox_inches="tight",
    )

    plt.show()


def plot_Teehat():
    return None


def plot_kappa_heatmap():
    return None


def plot_customV():
    return None
