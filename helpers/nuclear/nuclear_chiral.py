import numpy as np

from helpers.constants import Fpi, me, mN


def pnQRPA_suhon_2015_pion(
    Z: int, A: int, mode: str, double_fermi: bool, weak_magnetism: bool
) -> dict:
    """
    Return pion-exchange nuclear matrix elements for a supported isotope.

    Parameters
    ----------
    Z : int
        Proton number of the isotope.
    A : int
        Mass number of the isotope.
    mode : str
        Double-beta decay mode. Currently, only ``"2nbb"`` is supported.
    double_fermi : bool
        Select whether the double-Fermi contribution is included in the
        returned matrix-element dataset.
    weak_magnetism : bool
        If ``True``, include the weak-magnetism coupling ``gM`` in the
        returned dictionary.

    Returns
    -------
    dict
        Nuclear matrix elements and, when requested, the weak-magnetism
        coupling. The pion-exchange matrix elements are:

        * ``"MGTAA_mpi"``: axial-axial contribution.
        * ``"MGTAP_mpi"``: axial-pseudoscalar contribution.
        * ``"MGTPP_mpi"``: pseudoscalar-pseudoscalar contribution.

        For the double-Fermi dataset, the returned key is
        ``"MGTVV_mpi"``.

    Raises
    ------
    ValueError
        If ``mode`` is unsupported or if the isotope is not available in the
        dataset.

    Notes
    -----
    The matrix elements are taken from a QRPA nuclear-matrix-element dataset
    consistent with the framework of Šimkovic et al.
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
    Compute the weak-magnetism correction factor for two-neutrino
    double-beta decay.

    Parameters
    ----------
    Ee1 : numpy.ndarray
        Total energy of electron 1 in MeV.
    Ee2 : numpy.ndarray
        Total energy of electron 2 in MeV.
    cnf : dict
        Calculation configuration containing the axial coupling ``"gA"`` and
        the weak-magnetism coupling ``"gM"``.

    Returns
    -------
    numpy.ndarray
        Weak-magnetism correction-factor values.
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
    """
    Compute multiplicative shifts to the zeroth- and second-order
    two-neutrino double-beta decay contributions.

    Parameters
    ----------
    gA : float
        Axial-vector coupling constant.
    gV : float
        Vector coupling constant.
    gM : float
        Weak-magnetism coupling constant.
    Q : float
        Energy release of the decay in MeV.
    rN : float
        Nuclear radius in the units used by the correction expressions.
    MGT1 : float
        Gamow-Teller nuclear matrix element.
    MGTAA_mpi : float
        Axial-axial pion-exchange nuclear matrix element.
    MGTAP_mpi : float
        Axial-pseudoscalar pion-exchange nuclear matrix element.
    MGTPP_mpi : float
        Pseudoscalar-pseudoscalar pion-exchange nuclear matrix element.

    Returns
    -------
    delta0 : float
        Multiplicative shift for the zeroth-order contribution.
    delta2 : float
        Multiplicative shift for the second-order contribution.
    """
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
