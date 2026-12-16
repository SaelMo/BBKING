"""Analytic point-Coulomb Dirac wavefunctions and electron factors."""

import numpy as np
from scipy.special import factorial, gamma

from helpers.constants import Nmax, alpha, me


def hyp1f1_approx(
    a: float | complex | np.ndarray,
    b: float | complex | np.ndarray,
    c: float | complex | np.ndarray,
    nmax: int = Nmax,
) -> np.ndarray:
    """Approximate the confluent hypergeometric function by a finite series.

    Parameters
    ----------
    a, b, c : scalar or numpy.ndarray
        First parameter, second parameter, and argument of 1F1(a; b; c).
    nmax : int, default=10
        Highest series index retained; terms from zero through ``nmax`` are
        included.

    Returns
    -------
    numpy.ndarray
        Complex-valued series approximation.
    """

    result = np.zeros_like(c, dtype=complex)

    for n in range(nmax + 1):
        result += (
            c**n * gamma(n + a) * gamma(b) / (gamma(n + 1) * gamma(a) * gamma(n + b))
        )
    return result


def dirac_coulomb_bound_wavefunctions(
    r: float, n: int, kappa: int, Z: int
) -> tuple[np.ndarray, np.ndarray, float]:
    """Evaluate point-Coulomb Dirac bound-state radial components.

    Parameters
    ----------
    r : float or array-like
        Radius in MeV^-1.
    n : int
        Principal quantum number.
    kappa : int
        Relativistic angular-momentum quantum number.
    Z : int
        Nuclear charge used in the point-Coulomb solution.

    Returns
    -------
    tuple
        ``(P, Q, Enk)``: large and small radial components and bound-state
        total energy in MeV. The component outputs follow the shape of ``r``.
    """
    nr: int = int(n - abs(kappa))
    S = np.sqrt(kappa**2 - (alpha * Z) ** 2)

    Enk = me / np.sqrt(1 + (alpha * Z) ** 2 / (nr + S) ** 2)
    p = np.sqrt(me**2 - Enk**2)
    z = 2 * p * r

    Bnk = np.sign(kappa) / gamma(2 * S + 1)
    Bnk *= np.sqrt(
        p**3
        * gamma(2 * S + nr + 1)
        / (factorial(nr) * 2 * me**2 * alpha * Z * (alpha * Z - kappa * p / me))
    )

    hyp1, hyp2 = hyp1f1_approx(-nr + 1, 2 * S + 1, z), hyp1f1_approx(-nr, 2 * S + 1, z)
    Jp, Jm = (
        nr * hyp1 + (kappa - alpha * Z * me / p) * hyp2,
        nr * hyp1 - (kappa - alpha * Z * me / p) * hyp2,
    )

    P = Bnk * z**S * np.exp(-z / 2) * np.sqrt((me + Enk) / me) * Jp
    Q = Bnk * z**S * np.exp(-z / 2) * np.sqrt((me - Enk) / me) * Jm

    return P, Q, float(Enk)


def dirac_coulomb_scattering_wavefunctions(
    T: float, r: float, kappa: int, Z: int
) -> tuple[float, float]:
    """Evaluate point-Coulomb Dirac scattering components at a radius.

    Parameters
    ----------
    T : float
        Electron kinetic energy in MeV.
    r : float
        Radius in MeV^-1.
    kappa : int
        Relativistic angular-momentum quantum number.
    Z : int
        Signed Coulomb charge number.

    Returns
    -------
    tuple[float, float]
        Real large and small radial components ``(g, f)``.

    Notes
    -----
    The momentum magnitude is floored at a small positive value in the
    implementation, including at threshold.
    """

    flip: int = -1 if (Z < 0 and kappa < 0) else 1

    E = T + me
    p = np.sqrt(max(E**2 - me**2, 1e-6))

    eta = alpha * Z * E / p
    S = np.sqrt(kappa**2 - (alpha * Z) ** 2)
    nu = np.angle(alpha * Z * (E + me) - 1j * (kappa + S) * p)

    Ak = (
        flip
        * np.exp(-np.pi * eta / 2)
        * np.abs(gamma(S + 1j * eta))
        / gamma(2 * S + 1)
        * (2 * p * r) ** S
    )

    Fk = (
        (S - 1j * eta)
        * np.exp(-1j * p * r + 1j * nu)
        * hyp1f1_approx(1 + S - 1j * eta, 2 * S + 1, 2 * 1j * p * r)
    )

    psi = Ak * Fk

    return float(np.real(psi)), float(-(p / (E + me)) * np.imag(psi))


def f_e_analytic(
    T: np.ndarray, rN: float, kappa: int, Z: int
) -> tuple[np.ndarray, np.ndarray]:
    """Calculate electron factors from analytic Coulomb and free wavefunctions.

    Parameters
    ----------
    T : numpy.ndarray
        Electron kinetic energies in MeV.
    rN : float
        Evaluation radius in MeV^-1.
    kappa : int
        Relativistic angular-momentum quantum number.
    Z : int
        Charge argument; the routine evaluates Coulomb solutions using
        ``-(Z + 2)``.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray]
        Dimensionless factors ``(F, E)`` formed from the Coulomb and free
        radial components.
    """

    n = len(T)

    cmg = np.empty(n)
    cmf = np.empty(n)
    cpg = np.empty(n)
    cpf = np.empty(n)
    fmg = np.empty(n)
    fmf = np.empty(n)
    fpg = np.empty(n)
    fpf = np.empty(n)

    for i, Ti in enumerate(T):
        cmg[i], cmf[i] = dirac_coulomb_scattering_wavefunctions(
            Ti, rN, +kappa, -(Z + 2)
        )
        cpg[i], cpf[i] = dirac_coulomb_scattering_wavefunctions(
            Ti, rN, -kappa, -(Z + 2)
        )
        fmg[i], fmf[i] = dirac_coulomb_scattering_wavefunctions(Ti, rN, +kappa, 0)
        fpg[i], fpf[i] = dirac_coulomb_scattering_wavefunctions(Ti, rN, -kappa, 0)
    F = (cmg**2 + cpf**2) / (fmg**2 + fpf**2)
    E = (2 * cmg * cpf) / (2 * fmg * fpf)

    return F, E


def analytical_fermi(
    T: np.ndarray,
    rN: float,
    kappa: int,
    Z: int,
    hard_radcorr: bool,
    full_pr: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Calculate analytic point-Coulomb electron factors on an energy grid.

    Parameters
    ----------
    T : numpy.ndarray
        One-dimensional electron kinetic-energy grid in MeV.
    rN : float
        Nuclear evaluation radius in MeV^-1.
    kappa : int
        Relativistic angular-momentum quantum number. Only ``kappa=-1`` is
        implemented.
    Z : int
        Signed charge argument. The routine uses ``-Z`` in the Coulomb
        expressions.
    hard_radcorr : bool
        If true, multiply both factors by ``4*S/(1 + S)**2``.
    full_pr : bool
        If true, retain the finite ``p*rN`` dependence of the radial
        functions; otherwise use the leading long-wavelength expression.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray]
        Dimensionless factors ``(F, E)``. In the long-wavelength branch,
        ``E`` is set equal to ``F``. In the full-radius branch, ``E`` is
        calculated from the large/small radial components as
        ``2*g_minus*f_plus*Ee/p``. Entries at zero momentum are zero.

    Raises
    ------
    ValueError
        If ``abs(kappa)`` is not one.
    """
    if abs(kappa) != 1:
        raise ValueError(
            "analytical_fermi is implemented only for the leading kappa = -1"
        )

    T = np.asarray(T, dtype=float)
    Ee: np.ndarray = T + me
    p: np.ndarray = np.sqrt(np.clip(Ee**2 - me**2, 0.0, None))
    daughter_Z: int = -Z
    S: float = np.sqrt(1.0 - (alpha * daughter_Z) ** 2)
    F: np.ndarray = np.zeros_like(Ee)
    E: np.ndarray = np.zeros_like(Ee)
    mask: np.ndarray = p > 0.0
    eta: np.ndarray = alpha * daughter_Z * Ee[mask] / p[mask]

    # Shared Coulomb factor: identical to the original long-wavelength F.
    F[mask] = (
        4.0
        / gamma(2.0 * S + 1.0) ** 2
        * (2.0 * p[mask] * rN) ** (2.0 * (S - 1.0))
        * np.exp(np.pi * eta)
        * np.abs(gamma(S + 1j * eta)) ** 2
    )
    E[mask] = F[mask]

    if full_pr:
        kappas: np.ndarray = np.array([-1.0, +1.0])
        i: int
        Ei: float
        pi: float
        eta_i: float
        common_prefactor: float
        hyp: np.ndarray
        e_izeta: np.ndarray
        W: np.ndarray
        prefactors: np.ndarray
        g_minus: float
        f_plus: float

        for i in np.flatnonzero(mask):
            Ei = Ee[i]
            pi = p[i]
            eta_i = alpha * daughter_Z * Ei / pi

            # Algebraically equal to the original full-radius prefactor.
            common_prefactor = np.sqrt(F[i]) * np.sqrt(S**2 + eta_i**2)
            hyp = hyp1f1_approx(
                complex(S, -eta_i),
                1.0 + 2.0 * S,
                complex(0.0, -2.0 * pi * rN),
            )
            e_izeta = np.sqrt((kappas - 1j * eta_i * me / Ei) / (S - 1j * eta_i))
            W = np.exp(1j * pi * rN) * e_izeta * hyp
            prefactors = kappas * common_prefactor

            g_minus = prefactors[0] * np.sqrt((Ei + me) / (2.0 * Ei)) * W[0].imag
            f_plus = prefactors[1] * np.sqrt((Ei - me) / (2.0 * Ei)) * W[1].real
            F[i] = g_minus**2 + f_plus**2
            E[i] = 2.0 * g_minus * f_plus * Ei / pi

    if hard_radcorr:
        correction: float = 4.0 * S / (1.0 + S) ** 2
        F[mask] *= correction
        E[mask] *= correction

    return F, E
