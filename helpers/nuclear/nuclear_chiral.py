"""Pion-exchange and weak-magnetism correction inputs for 2νββ."""

from typing import Any

import numpy as np
from numpy.typing import ArrayLike

from helpers.constants import Fpi, gM, gV, me, mN


def chiral_pion_nmes(cnf: dict) -> dict:
    """Return tabulated pion-exchange NMEs for the configured model and isotope.

    Parameters
    ----------
    cnf : dict
        Configuration containing ``interaction``, ``nuclear_model``,
        ``proton_number``, and ``nucleon_number``.

    Returns
    -------
    dict
        A copy of the tabulated axial-axial, axial-pseudoscalar,
        pseudoscalar-pseudoscalar, and Fermi pion-exchange matrix elements.

    Raises
    ------
    ValueError
        If the interaction is not ``"2nbb"`` or the model/isotope has no
        tabulated values.

    References
    ----------
    S. el Morabit et al., arXiv:2412.14160.
    """

    if cnf["interaction"] != "2nbb":
        raise ValueError("Only 2nbb is supported.")

    CHIRAL_PION_NMES = {
        "QRPA_simko_2018": {
            (32, 76): {
                "MGTAA_mpi": 3.57,
                "MGTAP_mpi": -1.47,
                "MGTPP_mpi": 0.50,
                "MGTVV_mpi": -1.16,
            },
            (54, 136): {
                "MGTAA_mpi": 2.03,
                "MGTAP_mpi": -0.83,
                "MGTPP_mpi": 0.29,
                "MGTVV_mpi": -0.56,
            },
        },
        "NSM_menen_2018": {
            (32, 76): {
                "MGTAA_mpi": 1.91,
                "MGTAP_mpi": -0.66,
                "MGTPP_mpi": 0.22,
                "MGTVV_mpi": -0.42,
            },
            (54, 136): {
                "MGTAA_mpi": 1.55,
                "MGTAP_mpi": -0.56,
                "MGTPP_mpi": 0.19,
                "MGTVV_mpi": -0.38,
            },
        },
    }

    model = cnf["nuclear_model"]

    isotope = (
        cnf["proton_number"],
        cnf["nucleon_number"],
    )

    try:
        return CHIRAL_PION_NMES[model][isotope].copy()

    except KeyError:
        raise ValueError(
            f"Chiral pion-exchange NMEs unavailable for model={model}, isotope={isotope}."
        ) from None


def A_wm(Ee1: ArrayLike, Ee2: ArrayLike, kappa_wm: float) -> np.ndarray:
    """Evaluate the coefficient-weighted weak-magnetism correction kernel.

    Parameters
    ----------
    Ee1, Ee2 : array-like
        Total electron energies in MeV.
    kappa_wm : float
        Weak-magnetism coefficient, zero when the correction is disabled.

    Returns
    -------
    numpy.ndarray
        Correction values ``kappa_wm * (Ee1 + Ee2) *
        (2*Ee1*Ee2 - me**2)/(Ee1*Ee2)``.
    """
    electron_1 = np.asarray(Ee1, dtype=float)
    electron_2 = np.asarray(Ee2, dtype=float)
    return (
        kappa_wm
        * (electron_1 + electron_2)
        * (2 * electron_1 * electron_2 - me**2)
        / (electron_1 * electron_2)
    )


def weak_magnetism_kappa(cnf: dict[str, Any]) -> float:
    """Return the weak-magnetism coefficient for the configured axial coupling."""
    if not cnf["weak_magnetism"]:
        return 0.0
    return 2 * gM / (3 * mN * cnf["gA"])


def chiral_shift(cnf: dict[str, Any], nmes: dict[str, float]) -> tuple[float, float]:
    """Calculate the multiplicative chiral and weak-magnetism rate shifts.

    Parameters
    ----------
    cnf : dict[str, Any]
        Configuration containing the correction flags, ``Q``, ``gA``,
        ``rN``, ``MGT1``, and, if weak magnetism is enabled, ``gM``.
    nmes : dict[str, float]
        neutrinoless double beta decay NMEs for the configured model and isotope, containing
        ``MGTAA_mpi``, ``MGTAP_mpi``, ``MGTPP_mpi``, and ``MGTVV_mpi``

    Returns
    -------
    tuple[float, float]
        ``(delta0, delta2)`` multiplying the leading/quadratic and
        linear/fifth-order energy-spectrum contributions, respectively.

    Raises
    ------
    ValueError
        If an enabled correction requires a missing configuration value or
        matrix element.

    References
    ----------
    S. el Morabit et al., arXiv:2412.14160, Eqs. (14), (15), and (29).
    """
    delta0, delta2 = 1.0, 1.0
    gA = cnf["gA"]

    pion = me / (4 * np.pi * cnf["rN"] * Fpi**2)

    epsGT = (
        pion
        * gA**2
        / 6
        * (nmes["MGTAA_mpi"] - 2 * nmes["MGTAP_mpi"] + 4 * nmes["MGTPP_mpi"])
        if cnf["pion_exchange"]
        else 0.0
    )
    epsF = pion * gV**2 / 2 * nmes["MGTVV_mpi"] if cnf["double_fermi"] else 0.0

    x = (3 * epsGT - epsF) / cnf["MGT1"]
    delta0 += 4 / gA**2 * x
    delta2 += 2 / gA**2 * x

    if cnf["weak_magnetism"]:
        delta0 -= 2 * gM / (3 * mN * gA) * (cnf["Q"] + 2 * me)

    return delta0, delta2


def chiral_corr(cnf: dict) -> tuple[float, float]:
    """Prepare correction metadata and calculate the energy-spectrum shifts.

    Parameters
    ----------
    cnf : dict
        Configuration with chiral/weak-magnetism flags and the nuclear inputs
        required by any enabled correction.

    Returns
    -------
    tuple[float, float]
        Multipliers ``(delta0, delta2)``. The configuration is updated with
        ``kappa_wm``; when weak magnetism is enabled it also receives ``gM``.

    Raises
    ------
    ValueError
        If pion-exchange matrix elements are unavailable for the selected
        model and isotope.
    KeyError
        If a required configuration value is missing.
    """
    cnf["kappa_wm"] = weak_magnetism_kappa(cnf)
    if not (cnf["pion_exchange"] or cnf["weak_magnetism"]):
        return 1.0, 1.0
    nmes = chiral_pion_nmes(cnf) if cnf["pion_exchange"] else {}
    return chiral_shift(cnf, nmes)
