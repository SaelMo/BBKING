import numpy as np

from helpers.constants import Fpi, me, mN


def pnQRPA_suhon_2015_pion(cnf: dict) -> dict:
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

    if cnf["interaction"] != "2nbb":
        raise ValueError(f"Unsupported mode: {cnf['interaction']}")

    isotopes = {
        (32, 76): {
            False: {"MGTAA_mpi": 3.57, "MGTAP_mpi": -1.47, "MGTPP_mpi": 0.50},
            True:  {"MGTAA_mpi": 3.57, "MGTAP_mpi": -1.47, "MGTPP_mpi": 0.50, "MGTVV_mpi": -1.16},
        },
        (54, 136): {
            False: {"MGTAA_mpi": 2.03, "MGTAP_mpi": -0.83, "MGTPP_mpi": 0.29},
            True:  {"MGTAA_mpi": 2.03, "MGTAP_mpi": -0.83, "MGTPP_mpi": 0.29, "MGTVV_mpi": -0.56},
        },
    }
    
    try:
        nmes = isotopes[(cnf['proton_number'], cnf['nucleon_number'])][False].copy()
        if cnf["double_fermi"]:
            nmes["MGTVV_mpi"] = isotopes[(cnf['proton_number'], cnf['nucleon_number'])][True]["MGTVV_mpi"]
    except KeyError:
        raise ValueError(f"Chiral corrections are not implemented for (Z={cnf['proton_number']}, A={cnf['nucleon_number']})") from None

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
        2 * cnf["gM"] / (3 * mN * cnf["gA"]) * (Ee1 + Ee2) * (2 * Ee1 * Ee2 - me**2) / (Ee1 * Ee2)
    )


def chiral_shift(cnf, nmes):
    """
    Compute the chiral multiplicative shifts of the 2νββ rate.

    Parameters
    ----------
    cnf : dict
        BBKING configuration dictionary. The following entries are read:

        * ``"chiral_correction"`` (bool): include the pion-exchange shift.
        * ``"double_fermi"`` (bool): include the Fermi pion-exchange term
          ``epsilon_F`` together with ``epsilon_GT``.
        * ``"weak_magnetism"`` (bool): include the weak-magnetism shift.
        * ``"Q"`` (float): decay Q value in MeV.
        * ``"gA"`` (float): axial-vector coupling.
        * ``"rN"`` (float): nuclear radius in MeV^-1.
        * ``"MGT1"`` (float): leading Gamow-Teller matrix element
          ``M_GT^(-1)``.
        * ``"gM"`` (float): weak-magnetism coupling, required if
          ``weak_magnetism`` is ``True``.
    nmes : dict
        Pion-exchange nuclear matrix elements evaluated at the pion mass.
        Required when ``cnf["chiral_correction"]`` is ``True``:

        * ``"MGTAA_mpi"``: axial-axial contribution.
        * ``"MGTAP_mpi"``: axial-pseudoscalar contribution.
        * ``"MGTPP_mpi"``: pseudoscalar-pseudoscalar contribution.
        * ``"MGTVV_mpi"``: Fermi contribution, required only if
          ``cnf["double_fermi"]`` is ``True``.

    Returns
    -------
    delta0 : float
        Shift Delta_0 multiplying the leading phase-space factor G_0 and,
        through the overall prefactor, the xi_31^2 terms.
    delta2 : float
        Shift Delta_2 multiplying the xi_31 G_2 and xi_51 G_4 terms.

    Raises
    ------
    KeyError
        If a required configuration entry or matrix element is missing.

    Notes
    -----
    With ``x = (3 eps_GT - eps_F) / M_GT^(-1)``,

    ``Delta_0 = 1 + 4 x / gA^2 - 2 gM (Q + 2 m_e) / (3 m_N gA)``,

    ``Delta_2 = 1 + 2 x / gA^2``,

    where

    ``eps_GT = m_e gA^2 / (6 F_pi^2) / (4 pi R) (M_AA - 2 M_AP + 4 M_PP)``,

    ``eps_F = m_e gV^2 / (2 F_pi^2) / (4 pi R) M_F(m_pi)``.

    The vector coupling is fixed to its tree-level value ``gV = 1``. The
    weak-magnetism term enters only ``Delta_0``.

    References
    ----------
    S. el Morabit et al., arXiv:2412.14160, Eqs. (14), (15), (29).
    """
    delta0, delta2 = 1.0, 1.0
    gA = cnf["gA"]

    if cnf["chiral_correction"]:
        gV = 1.0  # tree level vector coupling
        pion = me / (4 * np.pi * cnf["rN"] * Fpi**2)

        epsGT = (
            pion
            * gA**2
            / 6
            * (nmes["MGTAA_mpi"] - 2 * nmes["MGTAP_mpi"] + 4 * nmes["MGTPP_mpi"])
        )
        epsF = pion * gV**2 / 2 * nmes["MGTVV_mpi"] if cnf["double_fermi"] else 0.0

        x = (3 * epsGT - epsF) / cnf["MGT1"]
        delta0 += 4 / gA**2 * x
        delta2 += 2 / gA**2 * x

    if cnf["weak_magnetism"]:
        delta0 -= 2 * cnf["gM"] / (3 * mN * gA) * (cnf["Q"] + 2 * me)

    return delta0, delta2


def chiral_corr(cnf: dict) -> tuple[float, float]:
    cnf["kappa_wm"] = 0.0
    if not (cnf["chiral_correction"] or cnf["weak_magnetism"]):
        return 1.0, 1.0
    nmes = pnQRPA_suhon_2015_pion(cnf) if cnf["chiral_correction"] else {}
    if cnf["weak_magnetism"]:
        cnf["gM"] = 4.7
        cnf["kappa_wm"] = 2 * cnf["gM"] / (3 * mN * cnf["gA"])
    return chiral_shift(cnf, nmes)

