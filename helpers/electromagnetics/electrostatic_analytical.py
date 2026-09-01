import numpy as np
from scipy.special import factorial, gamma

from helpers.constants import alpha, me


def hyp1f1_approx(
    a: float | np.ndarray, b: float | np.ndarray, c: float | np.ndarray, nmax: int = 10
) -> np.ndarray:
    """
    Goal:
        Calculate 1F1(a, b, c)using its power series expansion.
    Input:
        a (float or np.ndarray) -> first parameter of the confluent hypergeometric function
        b (float or np.ndarray) -> second parameter of the confluent hypergeometric function
        c (float or np.ndarray) -> third parameter of the confluent hypergeometric function
        nmax (int, optional) -> maximum number of terms in the series. Default is 10.
    Output:
        np.ndarray -> approximation to the confluent hypergeometric function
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
    Goal:
        Compute Dirac-Coulomb bound-state radial wavefunctions for a hydrogen-like nucleus,
        including large (P) and small (Q) components, and the bound-state energy.

    Input:
        r (float)     -> radial coordinate [MeV^-1]
        n (int)       -> principal quantum number
        kappa (int)   -> relativistic angular momentum quantum number
        Z (int)     -> nuclear charge

    Output:
        (P, Q, Enk) (tuple of np.ndarray)
            P (np.ndarray)   -> large radial component
            Q (np.ndarray)   -> small radial component
            Enk (float) -> bound-state energy [MeV]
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
    Goal:
        Compute Dirac-Coulomb scattering wavefunctions (large and small radial components)
        for an outgoing relativistic electron in a Coulomb field.

    Input:
        T (float)     -> kinetic energy of outgoing electron [MeV]
        r (float)     -> radius where wavefunction is evaluated [MeV^-1]
        kappa (int)   -> relativistic angular momentum quantum number
        Z (int)       -> nuclear charge of daughter nucleus

    Output:
        (g, f) (tuple of np.ndarray)
            g (np.ndarray) -> large radial component of wavefunction
            f (np.ndarray) -> small radial component of wavefunction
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
    Goal:
        Compute the Fermi function using the ratio of Coulomb and free Dirac
        scattering wavefunctions evaluated at finite radius.

    Input:
        T (np.ndarray)   -> electron kinetic energy [MeV]
        rN (float)   -> radial coordinate [MeV^-1]
        kappa (int) -> relativistic angular momentum quantum number
        Z (int)   -> nuclear charge

    Output:
        F (np.ndarray) -> Fermi function value (dimensionless)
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


def standard_fermi(
    T: np.ndarray, rN: float, kappa: int, Z: int, hard_radcorr
) -> tuple[np.ndarray, np.ndarray]:
    """
    Goal:
        Compute the standard relativistic Fermi function using an analytic Coulomb
        approximation for β-decay electrons.
    Input:
        T           -> electron kinetic energy [MeV]
        rN (float)   -> nuclear radius [MeV^-1]
        kappa (int) -> relativistic angular momentum quantum number
        Z (int)   -> nuclear charge
        mu (float)  -> 't Hooft parameter
    Output:
        F (np.ndarray) -> Fermi function value (dimensionless)
    """

    E: np.ndarray = T + me
    p: np.ndarray = np.sqrt(E**2 - me**2)

    S: float = np.sqrt(kappa**2 - (alpha * Z) ** 2)
    eta: np.ndarray = -alpha * Z * E / p

    Ffunc: np.ndarray = 2 * (1 + S) / gamma(1 + 2 * S) ** 2

    mu = np.exp(1/2 - np.euler_gamma) / rN
    Ffunc *= (2 * p / mu * np.exp(1/2 - np.euler_gamma)) ** (2 * (S - 1))
    Ffunc *= np.exp(np.pi * eta) * abs(gamma(S + 1j * eta)) ** 2
    if hard_radcorr:
        Ffunc *= 4 * S / (1 + S) ** 2
    Efunc: np.ndarray = Ffunc * p / E / kappa * np.sqrt(((kappa*E)**2-(S*me)**2)/(E**2 - me**2))
    return Ffunc, Efunc



