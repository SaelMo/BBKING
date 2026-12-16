"""Evaluate the implemented O(alpha) radiative correction and running couplings."""

import numpy as np
from scipy.integrate import quad
from scipy.special import spence

from helpers.constants import alpha, gV, me, mmu, mN, mtau


def Li2(z: np.ndarray) -> np.ndarray:
    """Evaluate the dilogarithm Li2(z) using SciPy's Spence function.

    Parameters
    ----------
    z : array-like
        Real or complex dilogarithm argument.

    Returns
    -------
    numpy.ndarray
        Dilogarithm values.
    """
    return spence(1 - z)


def K(z: np.ndarray, zp: np.ndarray, zm: np.ndarray) -> np.ndarray:
    """Evaluate the auxiliary logarithm-and-dilogarithm function used by Ieps.

    Parameters
    ----------
    z, zp, zm : array-like
        Arguments of the auxiliary function.

    Returns
    -------
    numpy.ndarray
        Auxiliary-function values.
    """
    term1 = 0.5 * np.log(((z - zm) * (zp - z)) / ((zp + z) * (zm + z))) ** 2
    term2 = 2.0 * Li2(2 * zm * (zp - z) / ((zp - zm) * (zm + z)))
    term3 = 2.0 * Li2(-2 * zp * (zm + z) / ((zp - zm) * (zp - z)))

    return -term1 - term2 - term3


def Ieps(b1: np.ndarray, b2: np.ndarray, y12: np.ndarray) -> np.ndarray:
    """Evaluate the dimensionally regularized angular function in the correction.

    Parameters
    ----------
    b1, b2 : array-like
        Velocity of electrons 1 and 2.
    y12 : array-like
        Cosine of the angle between the electron momenta.

    Returns
    -------
    numpy.ndarray
        Angular-function values, broadcast over the input arrays.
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
        (K(z=z2, zp=zp, zm=zm) - K(z=z1, zp=zp, zm=zm))
        * (1 - b1 * b2 * y12)
        / np.sqrt(a * (1 - b))
    )


def gsirlin(
    Ee1: np.ndarray,
    Ee2: np.ndarray,
    y12: np.ndarray,
    Q: float,
    mu: float,
) -> np.ndarray:
    """Evaluate the Sirlin kinematic function for two emitted electrons.

    Parameters
    ----------
    Ee1, Ee2 : array-like
        Total electron energies in MeV.
    y12 : array-like
        Cosine of the opening angle between the electron momenta.
    Q : float
        Decay energy release in MeV.
    mu : float
        Renormalization scale in MeV.

    Returns
    -------
    numpy.ndarray
        Real part of the kinematic function, broadcast over the input arrays.
    """

    b1 = np.sqrt(1 - (me / Ee1) ** 2)
    b2 = np.sqrt(1 - (me / Ee2) ** 2)
    w1 = np.arctanh(b1)
    w2 = np.arctanh(b2)
    A0 = 1 - b1 * b2 * y12
    s = 2 * me**2 + 2 * Ee1 * Ee2 * A0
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
    ) - 4 * me**2 / (A0 * Ee1 * Ee2) * (
        b12 * w12 + w1 * Ee2 / (b1 * Ee1) + w2 * Ee1 / (b2 * Ee2)
    )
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

    return term1 + term2 + term3


def lepton_species_count(mu: float) -> int:
    """Count charged-lepton species whose masses do not exceed the scale.

    Parameters
    ----------
    mu : float
        Energy scale in MeV.

    Returns
    -------
    int
        Number of electron, muon, and tau thresholds below the scale.
    """
    return int(mu >= me) + int(mu >= mmu) + int(mu >= mtau)


def alpha_RG(mu_chi: float) -> float:
    """Evaluate the one-loop running fine-structure constant at a scale.

    Parameters
    ----------
    mu_chi : scalar or array-like
        Input renormalization scale in MeV. The implementation converts it
        to the corresponding MS-bar scale by dividing by sqrt(e).

    Returns
    -------
    float or numpy.ndarray
        Running fine-structure constant.

    Raises
    ------
    ValueError
        If the converted scale is nonpositive.
    """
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


def gamma_of_alphamu(mu: float) -> float:
    """Evaluate the implemented anomalous-dimension expression at a scale.

    Parameters
    ----------
    mu : float
        Renormalization scale in MeV.

    Returns
    -------
    float or numpy.ndarray
        Anomalous-dimension value using ``alpha_RG(mu)`` and the active
        charged-lepton threshold count.
    """
    return (
        -3 / 4 * alpha_RG(mu) / np.pi
        + (5 * lepton_species_count(mu) / 24 + 5 / 32 - np.pi**2 / 6)
        * (alpha_RG(mu) / np.pi) ** 2
    )


def gV_running(mu: float) -> float:
    """Run the vector coupling from the nucleon scale to the requested scale.

    Parameters
    ----------
    mu : float
        Input scale in MeV. The integration endpoint is ``mu * sqrt(e)``.

    Returns
    -------
    float
        Evolved vector coupling, initialized at the implementation's
        reference value at the nucleon mass.
    """
    mu = float(mu) * np.sqrt(np.e)
    gV0 = gV + 0.01153  # @ mN = 938.918755685

    x0 = np.log(mN)
    x1 = np.log(mu)

    # Tell the integrator where the anomalous dimension jumps.
    lower, upper = sorted((x0, x1))
    masses = np.array([me, mmu, mtau])

    breakpoints = np.concatenate(
        [
            masses,
            np.sqrt(np.e) * masses,
        ]
    )

    thresholds = sorted(
        np.log(mass) for mass in breakpoints if lower < np.log(mass) < upper
    )

    integral, _ = quad(
        lambda x: gamma_of_alphamu(np.exp(x)),
        x0,
        x1,
        points=thresholds,
    )
    gV_run = gV0 * np.exp(integral)
    return gV_run


def radiative_correction(
    Ee1: np.ndarray,
    Ee2: np.ndarray,
    y12: np.ndarray,
    Q: float,
    mu: float,
) -> np.ndarray:
    """Return the combined running-coupling and Sirlin correction factor.

    Parameters
    ----------
    Ee1, Ee2 : array-like
        Total electron energies in MeV.
    y12 : array-like
        Cosine of the angle between the electron momenta.
    Q : float
        Decay energy release in MeV.
    mu : float or False
        Renormalization scale in MeV. ``False`` selects
        ``2 * (Q + 2 * me)``.

    Returns
    -------
    numpy.ndarray
        ``gV(mu)**4 + alpha_RG(mu) * gSirlin(...) / (2*pi)`` evaluated over
        the input kinematics.
    """
    if mu is False:
        mu = 2.0 * (Q + 2.0 * me)
    return gV_running(mu) ** 4 + (alpha_RG(mu) / (2 * np.pi)) * gsirlin(
        Ee1, Ee2, y12, Q, mu
    )
