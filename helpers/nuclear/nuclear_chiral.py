import numpy as np

from helpers.constants import Fpi, me, mN


def pnQRPA_suhon_2015_pion(
    Z: int, A: int, mode: str, double_fermi: bool, weak_magnetism: bool
) -> dict:
    """
    Goal:
        Return the nuclear matrix elements (NMEs) for a given isotope and decay mode.

    Input:
        Z (int) -> proton number
        A (int) -> nucleon number
        mode (str) -> decay mode ("0nbb" or "2nbb")

    Output:
        Nuclear Matrix Elements:
        - MGTAA_mpi : axial-axial contribution
        - MGTAP_mpi : axial-pseudoscalar contribution
        - MGTPP_mpi : pseudoscalar-pseudoscalar contribution

    Source:
        QRPA nuclear matrix element dataset consistent with Šimkovic et al. framework.
    """

    if mode != "2nbb":
        raise ValueError(f"Unsupported mode: {mode}")

    isotopes = {
        (54, 136): {
            False: {"MGTAA_mpi": 0.395, "MGTAP_mpi": -1.192, "MGTPP_mpi": 3.165},
            True: {"MGTVV_mpi": 3.165},
        },
    }

    try:
        nmes = isotopes[(Z, A)][double_fermi].copy()
    except KeyError:
        raise ValueError(f"Unknown isotope (Z={Z}, A={A})") from None

    if weak_magnetism:
        nmes["gM"] = 4.7

    return nmes


def A_wm(Ee1: np.ndarray, Ee2: np.ndarray, cnf: dict) -> np.ndarray:
    """
    Goal:
        Compute the weak-magnetism correction factor for the 2nbb decay rate.
    Input:
        Ee1 (np.ndarray) -> energy of the first electron in MeV
        Ee2 (np.ndarray) -> energy of the second electron in MeV
        cnf (dict) -> configuration dictionary
    Output:
        A_wm (np.ndarray) -> weak-magnetism correction factor
    """
    return (
        2
        * cnf["gM"]
        / (3 * mN * cnf["gA"])
        * (Ee1 + Ee2)
        * (2 * Ee1 * Ee2 - me**2)
        / (Ee1 * Ee2)
    )


def chiral_shift(
    gA: float,
    gV: float,
    gM: float,
    Q: float,
    rN: float,
    MGT1: float,
    MGTAA_mpi: float,
    MGTAP_mpi: float,
    MGTPP_mpi: float,
) -> tuple[float, float]:
    delta0, delta2 = 1, 1

    if "pion_correction" == True:
        epsGT = (
            me
            * gA**2
            / (6 * Fpi**2)
            * 1
            / (4 * np.pi * rN)
            * (MGTAA_mpi - MGTAP_mpi + 4 * MGTPP_mpi)
        )
        delta0 += 4 / gA**2 * 3 * epsGT
        delta2 += 2 / gA**2 * 3 * epsGT

    if "double_fermi" == True and "pion_correction" == True:
        epsF = (
            me
            * gV**2
            / (2 * Fpi**2)
            * 1
            / (4 * np.pi * rN)
            * (MGTAA_mpi - MGTAP_mpi + 4 * MGTPP_mpi)
        )
        delta0 += -epsF * 4 / gA**2 / MGT1
        delta2 += -epsF * 2 / gA**2 / MGT1

    if "weak_magnetism" == True:
        delta0 += -2 * gM / (3 * mN * gA) * (Q + 2 * me)

    return delta0, delta2
