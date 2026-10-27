import numpy as np
from scipy.integrate import quad
from scipy.special import spence

from helpers.constants import alpha, me, mmu, mN, mtau


def Li2(z: np.ndarray) -> np.ndarray:
    """
    Compute the dilogarithm function.

    The dilogarithm is defined by

    .. math::

       \\operatorname{Li}_2(z) = \\sum_{n=1}^{\\infty} \\frac{z^n}{n^2}

    within the region where this series converges and is extended
    analytically elsewhere.

    Parameters
    ----------
    z : numpy.ndarray
        Real or complex argument of the dilogarithm.

    Returns
    -------
    numpy.ndarray
        Dilogarithm values evaluated at ``z``.
    """
    return spence(1 - z)


def K(z: np.ndarray, zp: np.ndarray, zm: np.ndarray) -> np.ndarray:
    """
    Evaluate an auxiliary function used by :func:`Ieps`.

    Parameters
    ----------
    z : numpy.ndarray
        Argument of the auxiliary function.
    zp : numpy.ndarray
        Auxiliary complex argument.
    zm : numpy.ndarray
        Auxiliary complex argument.

    Returns
    -------
    numpy.ndarray
        Values of the auxiliary function.
    """
    term1 = 0.5 * np.log(((z - zm) * (zp - z)) / ((zp + z) * (zm + z))) ** 2
    term2 = 2.0 * Li2(2 * zm * (zp - z) / ((zp - zm) * (zm + z)))
    term3 = 2.0 * Li2(-2 * zp * (zm + z) / ((zp - zm) * (zp - z)))

    return -term1 - term2 - term3


def Ieps(b1: np.ndarray, b2: np.ndarray, y12: np.ndarray) -> np.ndarray:
    """
    Compute the dimensionally regularised angular function.

    This function arises in the treatment of the factor
    ```
    p_e1 * p_gamma^-1
    p_e2 * p_gamma^-1
    ```
    in radiative corrections to double-beta decay.

    Parameters
    ----------
    b1 : numpy.ndarray
        Speed of electron 1 in units where the speed of light is one.
    b2 : numpy.ndarray
        Speed of electron 2 in units where the speed of light is one.
    y12 : numpy.ndarray
        Cosine of the angle between the two electron momenta.

    Returns
    -------
    numpy.ndarray
        Values of the dimensionally regularised angular function.
    """

    a = b1**2 + b2**2 - 2 * b1 * b2 * y12
    b = 1 / a * (b1**2 * b2**2 - (b1 * b2 * y12) ** 2)
    c = np.sqrt(b / 4 / a)
    zp = 1 / np.sqrt(b) * (1 + np.sqrt(1 - b))
    zm = 1 / np.sqrt(b) * (1 - np.sqrt(1 - b))
    x1 = 1 / a * (b1**2 - b1 * b2 * y12)
    x2 = 1 / a * (b2**2 - b1 * b2 * y12)
    z1 = 1 / (2 * c) * (np.sqrt(x1**2 + 4 * c**2) - x1)
    z2 = 1 / (2 * c) * (np.sqrt(x2**2 + 4 * c**2) + x2)

    return (
        (K(z=z2, zp=zp, zm=zm) - K(z=z1, zp=zp, zm=zm)) * (1 - b1 * b2 * y12) / np.sqrt(a * (1 - b))
    )


def gSirlin(
    Ee1: np.ndarray,
    Ee2: np.ndarray,
    y12: np.ndarray,
    Q: float,
    mu: float,
) -> np.ndarray:
    """
    Compute the Sirlin function for radiative corrections.

    Parameters
    ----------
    Ee1 : numpy.ndarray
        Total energy of electron 1 in MeV.
    Ee2 : numpy.ndarray
        Total energy of electron 2 in MeV.
    y12 : numpy.ndarray
        Cosine of the angle between the two electron momenta.
    Q : float
        Energy release of the decay in MeV.
    mu : float
        't Hooft renormalisation scale in MeV.

    Returns
    -------
    numpy.ndarray
        Real-valued Sirlin-function values.
    """

    b1 = np.sqrt(1 - (me / Ee1) ** 2)
    b2 = np.sqrt(1 - (me / Ee2) ** 2)
    w1 = np.arctanh(b1)
    w2 = np.arctanh(b2)
    A0 = 1 - b1 * b2 * y12
    s = 2 * me**2 + 2 * Ee1 * Ee2 * (1 - b1 * b2 * y12)
    b12 = np.sqrt(1 - 4 * me**2 / s)
    w12 = np.arctanh(b12)
    Lmu = np.log(mu**2 / me**2)
    Qmeps = Q + 2 * me - Ee1 - Ee2

    term1 = (
        6 * w1 / b1
        + 6 * w2 / b2
        - 8 * w1**2 / b1
        - 8 * w2**2 / b2
        - 8 / b1 * Li2(2 * b1 / (1 + b1))
        - 8 / b2 * Li2(2 * b2 / (1 + b2))
        + 2 * (1 + b12**2) / b12 * (w12**2 + Li2(2 * b12 / (1 + b12)) - np.pi**2 / 2)
        + 3 * Lmu
        + Ieps(b1, b2, y12)
    )
    term2 = 2 * (np.log(me**2 / (4 * (Qmeps) ** 2)) + 137 / 30) * (
        3 - 2 * (w1 / b1 + w2 / b2) + (1 + b12**2) / b12 * w12
    ) - 4 * me**2 / (A0 * Ee1 * Ee2) * (b12 * w12 + w1 * Ee2 / (b1 * Ee1) + w2 * Ee1 / (b2 * Ee2))
    term3 = (
        -Qmeps
        / A0
        * (
            (1 - b2 / b1 * y12) / Ee1
            + (1 - b1 / b2 * y12) / Ee2
            + Qmeps
            / (21 * Ee1 * Ee2)
            * (2 - Ee1 * Ee2 / me**2 * (b1 / b2 + b2 / b1 - 2 * b1 * b2) * y12)
            - w1
            / (3 * b1 * Ee1)
            * (
                2
                + me**2 / (Ee1 * Ee2)
                - (3 - b1**2) * b2 / b1 * y12
                + Qmeps / (7 * Ee1) * (1 - y12 * b2 / b1)
            )
            - w2
            / (3 * b2 * Ee2)
            * (
                2
                + me**2 / (Ee1 * Ee2)
                - (3 - b2**2) * b1 / b2 * y12
                + Qmeps / (7 * Ee2) * (1 - y12 * b1 / b2)
            )
        )
    )

    return np.real(term1 + term2 + term3)


def n(mu):
    mu = np.asarray(mu, dtype=float)
    n = (mu >= me).astype(int) + (mu >= mmu).astype(int) + (mu >= mtau).astype(int)
    return n


def alpha_RG(mu_chi):
    # Standard MS-bar scale corresponding to the input mu_chi.
    mu_msbar = np.asarray(mu_chi, dtype=float) / np.sqrt(np.e)

    if np.any(mu_msbar <= 0):
        raise ValueError("The renormalization scale must be positive.")

    logs = (
        np.log(np.maximum(mu_msbar, me) / me)
        + np.log(np.maximum(mu_msbar, mmu) / mmu)
        + np.log(np.maximum(mu_msbar, mtau) / mtau)
    )
    return alpha / (1 - 2 * alpha / (3 * np.pi) * logs)


def gamma_of_alphamu(mu):
    return (-3/4 * alpha_RG(mu)/np.pi + (5 * n(mu)/24 + 5/32 - np.pi**2/6) * (alpha_RG(mu)/np.pi)**2)


def gV(mu):        
    mu = np.asarray(mu, dtype=float) * np.sqrt(np.e)
    gV0 = 1.01153 # @ mN = 938.918755685

    x0 = np.log(mN)
    x1 = np.log(mu)

    # Tell the integrator where the anomalous dimension jumps.
    lower, upper = sorted((x0, x1))
    masses = np.array([me, mmu, mtau])

    breakpoints = np.concatenate([
        masses,
        np.sqrt(np.e) * masses,
    ])

    thresholds = sorted(
        np.log(mass)
        for mass in breakpoints
        if lower < np.log(mass) < upper
    )

    integral, _ = quad(
        lambda x: gamma_of_alphamu(np.exp(x)),
        x0,
        x1,
        points=thresholds,
    )
    gV = gV0*np.exp(integral)
    return gV


def radiative_correction(
    Ee1: np.ndarray,
    Ee2: np.ndarray,
    y12: np.ndarray,
    Q: float,
    mu: float,
) -> np.ndarray:
    """
    Compute the radiative correction factor.

    Parameters
    ----------
    Ee1 : numpy.ndarray
        Total energy of electron 1 in MeV.
    Ee2 : numpy.ndarray
        Total energy of electron 2 in MeV.
    y12 : numpy.ndarray
        Cosine of the angle between the two electron momenta.
    Q : float
        Energy release of the decay in MeV.
    mu : float
        't Hooft renormalisation scale in MeV.

    Returns
    -------
    numpy.ndarray
        Radiative correction factor values.
    """
    if mu is False:
        mu = 2.0 * (Q + 2.0 * me)
    return gV(mu)**4 + (alpha_RG(mu) / (2 * np.pi)) * gSirlin(Ee1, Ee2, y12, Q, mu)
