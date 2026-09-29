import numpy as np
from scipy.special import factorial, gamma

from helpers.constants import alpha, me


def hyp1f1_approx(
    a: float | complex | np.ndarray,
    b: float | complex | np.ndarray,
    c: float | complex | np.ndarray,
    nmax: int = 10,
) -> np.ndarray:
    """
    Approximate the confluent hypergeometric function using its power-series
    expansion.

    Parameters
    ----------
    a : float, complex, or numpy.ndarray
        First parameter of the confluent hypergeometric function.
    b : float, complex, or numpy.ndarray
        Second parameter of the confluent hypergeometric function.
    c : float, complex, or numpy.ndarray
        Argument of the confluent hypergeometric function.
    nmax : int, optional
        Maximum number of terms retained in the series. Defaults to ``10``.

    Returns
    -------
    numpy.ndarray
        Approximation to the confluent hypergeometric function.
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
    """
    Compute Dirac-Coulomb bound-state radial wavefunctions for a hydrogen-like
    nucleus.

    The calculation returns the large and small radial components and the
    bound-state energy.

    Parameters
    ----------
    r : float
        Radial coordinate in MeV^-1.
    n : int
        Principal quantum number.
    kappa : int
        Relativistic angular-momentum quantum number.
    Z : int
        Nuclear charge.

    Returns
    -------
    P : numpy.ndarray
        Large radial component.
    Q : numpy.ndarray
        Small radial component.
    Enk : float
        Bound-state energy in MeV.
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
    """
    Compute Dirac-Coulomb scattering radial wavefunctions for an outgoing
    relativistic electron in a Coulomb field.

    Parameters
    ----------
    T : float
        Kinetic energy of the outgoing electron in MeV.
    r : float
        Radius at which to evaluate the wavefunction, in MeV^-1.
    kappa : int
        Relativistic angular-momentum quantum number.
    Z : int
        Nuclear charge of the daughter nucleus.

    Returns
    -------
    g : float
        Large radial component of the scattering wavefunction.
    f : float
        Small radial component of the scattering wavefunction.
    """
    # Note, need to make this mode sensitive for Z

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
    """
    Compute electron factors from Coulomb and free Dirac scattering
    wavefunctions evaluated at a finite nuclear radius.

    Parameters
    ----------
    T : numpy.ndarray
        Electron kinetic energies in MeV.
    rN : float
        Nuclear radius in MeV^-1.
    kappa : int
        Relativistic angular-momentum quantum number.
    Z : int
        Nuclear charge.

    Returns
    -------
    F : numpy.ndarray
        Dimensionless Fermi-function values.
    E : numpy.ndarray
        Dimensionless electron-factor values constructed from the radial
        wavefunction components.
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


def _analytical_fermi_long_wavelength(F, E, Z, Ee, p, S, rN, mask):
    """
    Compute leading long-wavelength analytic point-Coulomb factors.

    This helper evaluates the leading analytic Fermi-function expression,
    retaining only the lowest-order long-wavelength contribution in ``p rN``.
    It corresponds to the simplified point-Coulomb treatment in which the
    current-density factor is constructed as ``E = F * p / Ee``.

    Parameters
    ----------
    F : numpy.ndarray
        Preallocated charge-density electron-factor array. Values satisfying
        ``mask`` are updated in place.
    E : numpy.ndarray
        Preallocated current-density electron-factor array. Values satisfying
        ``mask`` are updated in place.
    Z : int or float
        Positive daughter nuclear-charge magnitude.
    Ee : numpy.ndarray
        Total electron energies in MeV.
    p : numpy.ndarray
        Electron momenta in MeV.
    S : float
        Relativistic Coulomb parameter for the leading ``|kappa| = 1``
        sector.
    rN : float
        Nuclear radius in MeV^-1.
    mask : numpy.ndarray
        Boolean array selecting entries with nonzero electron momentum.

    Returns
    -------
    F : numpy.ndarray
        Updated charge-density electron factors.
    E : numpy.ndarray
        Updated current-density electron factors.

    Notes
    -----
    The input arrays are modified in place and returned for convenience.
    Entries outside ``mask`` are unchanged.
    """
    eta = alpha * Z * Ee[mask] / p[mask]

    F[mask] = (
        4.0
        / gamma(2.0 * S + 1.0) ** 2
        * (2.0 * p[mask] * rN) ** (2.0 * (S - 1.0))
        * np.exp(np.pi * eta)
        * np.abs(gamma(S + 1j * eta)) ** 2
    )

    E[mask] = F[mask] * p[mask] / Ee[mask]
    return F, E


def _analytical_fermi_full_pr(F, E, Z, Ee, p, S, rN, mask):
    """
    Compute full analytic point-Coulomb electron factors.

    This helper retains the finite ``p rN`` dependence of the analytic
    Dirac-Coulomb scattering solution at the nuclear radius. It constructs
    the electron factors from the leading radial components ``g_-1`` and
    ``f_+1``.

    Parameters
    ----------
    F : numpy.ndarray
        Preallocated charge-density electron-factor array. Values satisfying
        ``mask`` are updated in place.
    E : numpy.ndarray
        Preallocated current-density electron-factor array. Values satisfying
        ``mask`` are updated in place.
    Z : int or float
        Positive daughter nuclear-charge magnitude.
    Ee : numpy.ndarray
        Total electron energies in MeV.
    p : numpy.ndarray
        Electron momenta in MeV.
    S : float
        Relativistic Coulomb parameter for the leading ``|kappa| = 1``
        sector.
    rN : float
        Nuclear radius in MeV^-1.
    mask : numpy.ndarray
        Boolean array selecting entries with nonzero electron momentum.

    Returns
    -------
    F : numpy.ndarray
        Updated charge-density electron factors.
    E : numpy.ndarray
        Updated current-density electron factors.

    Notes
    -----
    The factors are constructed as ``F = g_-1**2 + f_+1**2`` and
    ``E = 2 * g_-1 * f_+1``. The confluent hypergeometric function is
    evaluated with :func:`hyp1f1_approx`.

    The input arrays are modified in place and returned for convenience.
    Entries outside ``mask`` are unchanged.
    """
    # Full analytic point-Coulomb expression: retains finite p rN.
    # Components correspond to g_{-1} and f_{+1}.

    kappas = np.array([-1.0, +1.0])

    for i in np.flatnonzero(mask):
        Ei = Ee[i]
        pi = p[i]
        eta = alpha * Z * Ei / pi

        common_prefactor = (
            (1.0 / (pi * rN))
            * np.abs(gamma(1.0 + S + 1j * eta))
            / gamma(1.0 + 2.0 * S)
            * (2.0 * pi * rN) ** S
            * np.exp(np.pi * eta / 2.0)
        )

        hyp = hyp1f1_approx(
            complex(S, -eta),
            1.0 + 2.0 * S,
            complex(0.0, -2.0 * pi * rN),
        )

        e_izeta = np.sqrt((kappas - 1j * eta * me / Ei) / (S - 1j * eta))

        W = np.exp(1j * pi * rN) * e_izeta * hyp
        prefactors = kappas * common_prefactor

        g_minus = prefactors[0] * np.sqrt((Ei + me) / (2.0 * Ei)) * W[0].imag
        f_plus = prefactors[1] * np.sqrt((Ei - me) / (2.0 * Ei)) * W[1].real

        F[i] = g_minus**2 + f_plus**2
        E[i] = 2.0 * g_minus * f_plus
    return F, E


def analytical_fermi(
    T: np.ndarray,
    rN: float,
    kappa: int,
    Z: int,
    hard_radcorr: bool,
    full_pr: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Compute analytic point-Coulomb electron factors.

    Parameters
    ----------
    T : numpy.ndarray
        Electron kinetic energies in MeV.
    rN : float
        Nuclear radius in MeV^-1.
    kappa : int
        Relativistic angular-momentum quantum number. Only the leading
        ``|kappa| = 1`` sector is implemented.
    Z : int
        Signed or unsigned daughter nuclear charge.
    hard_radcorr : bool
        Whether to apply the hard UV correction.
    long_wavelength_approximation : bool
        Whether to retain only the leading long-wavelength ``p rN -> 0``
        expression. If ``False``, retain the full analytic ``p rN``
        dependence of the point-Coulomb Dirac wavefunctions.

    Returns
    -------
    F : numpy.ndarray
        Charge-density electron factor.
    E : numpy.ndarray
        Current-density electron factor.
    """
    if abs(kappa) != 1:
        raise ValueError(
            "analytical_fermi is implemented only for the leading "
            "|kappa| = 1 sector."
        )
    T = np.asarray(T, dtype=float)
    Ee = T + me
    p = np.sqrt(np.clip(Ee**2 - me**2, 0.0, None))

    daughter_Z = abs(Z)
    S = np.sqrt(1.0 - (alpha * daughter_Z) ** 2)

    F = np.zeros_like(Ee)
    E = np.zeros_like(Ee)

    mask = p > 0.0

    if full_pr:
        F, E = _analytical_fermi_full_pr(F, E, daughter_Z, Ee, p, S, rN, mask)
    else:
        F, E = _analytical_fermi_long_wavelength(F, E, daughter_Z, Ee, p, S, rN, mask)
    if hard_radcorr:
        correction = 4.0 * S / (1.0 + S) ** 2
        F[mask] *= correction
        E[mask] *= correction
    return F, E
