"""Integrate 2νββ phase space and evaluate differential decay observables."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import TypeAlias

import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.typing import ArrayLike, NDArray
from scipy.interpolate import CubicSpline

from helpers.constants import Gbeta, energy_density, hbar, me, sectoyr, tolE
from helpers.nuclear.nuclear_chiral import A_wm

FloatArray: TypeAlias = NDArray[np.float64]
PhaseSpaceFactors: TypeAlias = dict[str, float]


def tildeIn(a: ArrayLike, b: ArrayLike, n: str) -> FloatArray:
    """Evaluate a neutrino-integrated polynomial in the Šimković expansion.

    Parameters
    ----------
    a : array-like
        Sum of the two neutrino energies in MeV.
    b : array-like
        Difference between the total electron energies in MeV.
    n : {"0", "2", "22", "4"}
        Expansion-polynomial label.

    Returns
    -------
    FloatArray
        Dimensionless polynomial values, broadcast over ``a`` and ``b``.

    Raises
    ------
    ValueError
        If ``n`` is not a supported label.

    References
    ----------
    F. Šimković et al., Physical Review C, 97, 034315 (2018).
    """
    a, b = np.broadcast_arrays(np.asarray(a, dtype=float), np.asarray(b, dtype=float))
    m2 = (2.0 * me) ** 2
    if n == "0":
        return np.ones_like(a)
    if n == "2":
        return (a**2 + 7.0 * b**2) / (14.0 * m2)
    if n == "22":
        return (a**4 - 6.0 * a**2 * b**2 + 21.0 * b**4) / (336.0 * m2**2)
    if n == "4":
        return (a**4 + 18.0 * a**2 * b**2 + 21.0 * b**4) / (168.0 * m2**2)
    raise ValueError("n must be one of: '0', '2', '22', or '4'.")


def _labels(order: int, weak_magnetism: bool = False) -> tuple[str, ...]:
    """Return the factor labels used at the requested expansion order.

    Parameters
    ----------
    order : int
        Nuclear expansion order: 0, 1, or 2.
    weak_magnetism : bool, default=False
        If true, append the weak-magnetism label ``"M"``.

    Returns
    -------
    tuple[str, ...]
        Labels ``("0",)``, ``("0", "2")``, or
        ``("0", "2", "22", "4")``, optionally followed by ``"M"``.

    Raises
    ------
    ValueError
        If ``order`` is not 0, 1, or 2, or is a boolean.
    """
    if isinstance(order, bool) or order not in (0, 1, 2):
        raise ValueError("nuclear order must be 0, 1, or 2.")
    labels = {0: ("0",), 1: ("0", "2"), 2: ("0", "2", "22", "4")}[order]
    return labels + ("M",) if weak_magnetism else labels


def _phase_space_prefactor() -> float:
    """Return the common natural-unit normalization for the G and H integrals.

    Returns
    -------
    float
        Common prefactor formed from the electron mass, weak coupling, and
        numerical constants.
    """
    return float(me * (Gbeta * me**2) ** 4 / (8.0 * np.pi**7 * np.log(2.0) * me**11))


def electron_factor_grid(
    output_energy: ArrayLike,
    Q: float,
    points: int = energy_density,
) -> FloatArray:
    """Build a kinetic-energy grid for evaluating electron factors.

    Parameters
    ----------
    output_energy : array-like
        Requested summed-electron output grid in MeV. Its positive values are
        added to the interpolation grid.
    Q : float
        Decay Q value in MeV; the logarithmic part of the grid ends at Q.
    points : int, default=800
        Number of logarithmically spaced points from ``tolE`` to Q.

    Returns
    -------
    FloatArray
        Sorted unique electron kinetic energies in MeV.
    """
    output_energy = np.asarray(output_energy, dtype=float).reshape(-1)
    upper_energy = Q

    return np.unique(
        np.concatenate(
            (
                np.geomspace(tolE, upper_energy, points),
                output_energy[output_energy >= tolE],
            )
        )
    )


def _interpolator(
    energy_list: np.ndarray,
    values: np.ndarray,
    name: str,
) -> Callable[[ArrayLike], FloatArray]:
    """Create a cubic-spline interpolator that does not extrapolate.

    Parameters
    ----------
    energy_list : numpy.ndarray
        Strictly increasing kinetic-energy grid in MeV.
    values : numpy.ndarray
        Factor values tabulated on the grid.
    name : str
        Factor name used in error messages.

    Returns
    -------
    callable
        A function that evaluates the interpolated factor at scalar or
        array-like kinetic energies in MeV.

    Raises
    ------
    ValueError
        If the arrays have incompatible lengths, contain non-finite values,
        contain fewer than two points, or the energy grid is not strictly
        increasing. Evaluation also raises this error outside the tabulated
        range, apart from floating-point endpoint tolerance.
    """
    energy = np.asarray(energy_list, dtype=float).reshape(-1)
    factor = np.asarray(values, dtype=float).reshape(-1)

    if energy.size < 2 or factor.size != energy.size:
        raise ValueError(f"{name} must match an energy grid with at least two points.")
    if np.any(~np.isfinite(energy)) or np.any(~np.isfinite(factor)):
        raise ValueError(f"{name} and its energy grid must be finite.")
    if np.any(np.diff(energy) <= 0.0):
        raise ValueError("energy_list must be strictly increasing.")
    spline = CubicSpline(energy, factor, extrapolate=False)
    lower = float(energy[0])
    upper = float(energy[-1])
    tolerance = 100.0 * np.finfo(float).eps * max(1.0, abs(lower), abs(upper))

    def evaluate(kinetic_energy: ArrayLike) -> FloatArray:
        """
        Evaluate the bounded factor interpolator.

        Parameters
        ----------
        kinetic_energy : ArrayLike
            Electron kinetic energy or energies in MeV.

        Returns
        -------
        FloatArray
            Interpolated factor values.

        Raises
        ------
        ValueError
            If any requested energy lies outside the tabulated interpolation
            interval.
        """
        kinetic = np.asarray(kinetic_energy, dtype=float)

        if np.any(kinetic < lower - tolerance) or np.any(kinetic > upper + tolerance):
            raise ValueError(
                f"{name} was requested outside its tabulated range [{lower:.6g}, {upper:.6g}] MeV."
            )
        return np.asarray(spline(np.clip(kinetic, lower, upper)), dtype=float)

    return evaluate


def _phase_space_integral(
    Q: float,
    label: str,
    fermi: Callable[[ArrayLike], FloatArray],
    current: Callable[[ArrayLike], FloatArray],
    angular: bool,
    quadrature_order: int,
    radiative: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray] | None,
    exchange,
    kappa_wm: float = 0.0,
) -> float:
    """Integrate one G or H phase-space factor using Gauss-Legendre quadrature.

    Parameters
    ----------
    Q : float
        Decay Q value in MeV.
    label : {"0", "2", "22", "4", "M"}
        Expansion label; ``"M"`` selects the coefficient-weighted
        weak-magnetism correction.
    fermi : callable
        Interpolator for the charge-density electron factor F.
    current : callable
        Interpolator for the current-density electron factor E.
    angular : bool
        If true, calculate H; otherwise, calculate G.
    quadrature_order : int
        Number of Gauss-Legendre nodes per integration variable.
    radiative : callable or None
        Optional correction callback with signature
        ``radiative(Ee1, Ee2, y12)``. Radiative H integration is unsupported.
    kappa_wm : float, default=0.0
        Weak-magnetism coefficient applied inside the M integral.
    kappa_wm : float, default=0.0
        Weak-magnetism coefficient applied inside the M integral.

    Returns
    -------
    float
        Integrated phase-space factor in natural units.

    Raises
    ------
    ValueError
        If the quadrature order is below 8 or Q is too small for the endpoint
        tolerance.
    NotImplementedError
        If a radiative correction is supplied for an H integral.

    Notes
    -----
    The quadrature covers summed-electron kinetic energy and the electron
    energy asymmetry. When radiative corrections are active for G, the
    electron opening-angle cosine is integrated over [-1, 1].
    """
    if quadrature_order < 8:
        raise ValueError("quadrature_order must be at least 8.")

    lower_sum = 2.0 * tolE
    upper_sum = Q - tolE
    if upper_sum <= lower_sum:
        raise ValueError("Q value is too small for the configured endpoint tolerance.")
    nodes, weights = leggauss(quadrature_order)
    sum_energy = 0.5 * (upper_sum - lower_sum) * (nodes + 1.0) + lower_sum
    sum_weights = 0.5 * (upper_sum - lower_sum) * weights

    maximum_difference = 1.0 - 2.0 * tolE / sum_energy
    difference = 0.5 * maximum_difference[:, None] * (nodes[None, :] + 1.0)
    difference_weights = 0.5 * maximum_difference[:, None] * weights[None, :]

    kinetic_1 = 0.5 * sum_energy[:, None] * (1.0 + difference)
    kinetic_2 = 0.5 * sum_energy[:, None] * (1.0 - difference)
    electron_1 = kinetic_1 + me
    electron_2 = kinetic_2 + me

    beta_1 = np.sqrt(np.clip(1.0 - (me / electron_1) ** 2, 0.0, None))
    beta_2 = np.sqrt(np.clip(1.0 - (me / electron_2) ** 2, 0.0, None))
    neutrino_sum = Q - sum_energy[:, None]
    energy_difference = electron_1 - electron_2

    base = electron_1**2 * electron_2**2 * beta_1 * beta_2 * neutrino_sum**5 / 30.0

    fermi_pair = fermi(kinetic_1) * fermi(kinetic_2)

    current_pair = current(kinetic_1) * current(kinetic_2)

    if label == "M":
        energy_polynomial = A_wm(electron_1, electron_2, kappa_wm)
        angular_polynomial = np.zeros_like(energy_polynomial)
    else:
        energy_polynomial = tildeIn(neutrino_sum, energy_difference, label)

        if label == "22":
            i4 = tildeIn(neutrino_sum, energy_difference, "4")
            angular_polynomial = (5.0 * energy_polynomial - i4) / 3.0
        else:
            angular_polynomial = energy_polynomial

    if radiative is None:
        if angular:
            correction = beta_1 * beta_2 * current_pair * energy_polynomial
        else:
            correction = fermi_pair * energy_polynomial

    else:
        if angular:
            raise NotImplementedError("Radiatively corrected H factors are not yet implemented.")

        y12 = nodes[None, None, :]
        y12_weights = weights[None, None, :]

        tree_kernel = (fermi_pair * energy_polynomial)[:, :, None] - y12 * (
            beta_1 * beta_2 * current_pair * angular_polynomial
        )[:, :, None]

        radiative_factor = radiative(
            electron_1[:, :, None],
            electron_2[:, :, None],
            y12,
        )

        correction = 0.5 * np.sum(
            y12_weights * tree_kernel * radiative_factor,
            axis=2,
        )

    if exchange is None:
        exchange_corr = 1.0
    else:
        exchange_corr = exchange(kinetic_1, kinetic_2)

    integrand = sum_energy[:, None] * base * correction * exchange_corr

    prefactor = _phase_space_prefactor()
    integrated = prefactor * np.sum(integrand * difference_weights * sum_weights[:, None])
    return float(integrated)


def GH(
    energy_list: np.ndarray,
    Q: float,
    F: np.ndarray,
    E: np.ndarray,
    order: int,
    output_mode: Sequence[str] | str,
    radiative: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray] | None,
    exchange,
    weak_magnetism: bool = False,
    quadrature_order: int = 64,
    kappa_wm: float = 0.0,
) -> tuple[PhaseSpaceFactors, PhaseSpaceFactors]:
    """Calculate the 2νββ energy-spectrum G factors and optional angular H factors.

    Parameters
    ----------
    energy_list : numpy.ndarray
        Strictly increasing electron kinetic-energy grid in MeV.
    Q : float
        Decay Q value in MeV.
    F : numpy.ndarray
        Charge-density factors evaluated on ``energy_list``.
    E : numpy.ndarray
        Current-density factors evaluated on ``energy_list``.
    order : int
        Nuclear expansion order: 0, 1, or 2.
    output_mode : sequence of str or str
        H factors are requested if this contains ``"ang_cor"`` or
        ``"dGamma/dTe1dTe2dy12"``.
    radiative : callable or None
        Optional correction callback with signature
        ``radiative(Ee1, Ee2, y12)``. It supplies the combined radiative and
        running-coupling factor used in the G integrals.
    weak_magnetism : bool, default=False
        If true, include the coefficient-weighted weak-magnetism correction
        under label ``"M"`` in G.
    quadrature_order : int, default=64
        Number of Gauss-Legendre nodes per integration variable.
    kappa_wm : float, default=0.0
        Weak-magnetism coefficient included inside the M integral.
    kappa_wm : float, default=0.0
        Weak-magnetism coefficient included inside the M integral.

    Returns
    -------
    tuple[PhaseSpaceFactors, PhaseSpaceFactors]
        ``(G, H)``. G contains factors through the requested order and,
        optionally, ``"M"``. H is empty unless an angular output was
        requested; H is evaluated without radiative or weak-magnetism terms.

    Raises
    ------
    ValueError
        If Q is not positive and finite or the interpolation data are invalid.
    TypeError
        If ``radiative`` is neither callable nor None.
    NotImplementedError
        If radiative corrections are requested for H factors.

    References
    ----------
    F. Šimković et al., Physical Review C, 97, 034315 (2018).
    """

    modes = {output_mode} if isinstance(output_mode, str) else set(output_mode)
    need_h = bool({"ang_cor", "dGamma/dTe1dTe2dy12"} & modes)

    if radiative is not None and need_h:
        raise NotImplementedError("Radiatively corrected H factors are not yet implemented.")

    fermi = _interpolator(energy_list, F, "F")
    current = _interpolator(energy_list, E, "E")

    G: PhaseSpaceFactors = {}

    for label in _labels(order, weak_magnetism):
        G[label] = _phase_space_integral(
            Q,
            label,
            fermi,
            current,
            angular=False,
            quadrature_order=quadrature_order,
            radiative=radiative,
            exchange = exchange,
            kappa_wm=kappa_wm,
        )

    H = (
        {
            label: _phase_space_integral(
                Q,
                label,
                fermi,
                current,
                angular=True,
                quadrature_order=quadrature_order,
                radiative=None,
                exchange = exchange,
            )
            for label in _labels(order)
        }
        if need_h
        else {}
    )

    return G, H


def _coefficients(xi31, xi51, delta0, delta2):
    """Return coefficients multiplying the energy-spectrum phase-space factors.

    ``delta0`` multiplies the leading and xi31-squared terms; ``delta2``
    multiplies the xi31 and xi51 terms. The M integral already includes
    ``kappa_wm``.

    Returns
    -------
    dict[str, float]
        Coefficients keyed by expansion label.
    """
    x2 = xi31**2
    return {
        "0": delta0,
        "2": delta2 * xi31,
        "22": delta0 * x2 / 3.0,
        "4": delta2 * xi51 + delta0 * x2 / 3.0,
        "M": 1.0,
    }


def _shape_weights(
    neutrino_sum: ArrayLike,
    energy_difference: ArrayLike,
    nuclear_order: int,
    xi31: float,
    xi51: float,
    delta0=1.0,
    delta2=1.0,
    kappa_wm=0.0,
    electron_1=None,
    electron_2=None,
) -> tuple[FloatArray, FloatArray]:
    """Evaluate expansion weights for energy and angular kernels.

    Parameters
    ----------
    neutrino_sum : array-like
        Sum of neutrino energies in MeV.
    energy_difference : array-like
        Difference between total electron energies in MeV.
    nuclear_order : int
        Nuclear expansion order: 0, 1, or 2.
    xi31, xi51 : float
        Nuclear expansion ratios.
    delta0, delta2 : float, default=1.0
        Multipliers for the leading/quadratic and linear/fifth-order energy
        contributions, respectively.
    kappa_wm : float, default=0.0
        Weak-magnetism coefficient included in the energy weight.
    electron_1, electron_2 : array-like, optional
        Total electron energies in MeV, used when ``kappa_wm`` is nonzero.

    Returns
    -------
    tuple[FloatArray, FloatArray]
        Energy-spectrum and angular-correlation weights.
    """
    i2 = tildeIn(neutrino_sum, energy_difference, "2")
    i22 = tildeIn(neutrino_sum, energy_difference, "22")
    i4 = tildeIn(neutrino_sum, energy_difference, "4")

    c = _coefficients(xi31, xi51, delta0, delta2)

    active_labels = set(_labels(nuclear_order))
    for label in ("0", "2", "22", "4"):
        if label not in active_labels:
            c[label] = 0.0
    energy_weight = c["0"] + c["2"] * i2 + c["22"] * i22 + c["4"] * i4
    if kappa_wm != 0.0:
        if electron_1 is None or electron_2 is None:
            raise ValueError("Electron energies are required for weak magnetism.")
        energy_weight = energy_weight + c["M"] * A_wm(electron_1, electron_2, kappa_wm)

    angular_weight = c["0"] + c["2"] * i2 + c["22"] * (5.0 * i22 - i4) / 3.0 + c["4"] * i4

    return energy_weight, angular_weight


def _factor_pair(
    values: ArrayLike | tuple[ArrayLike, ArrayLike],
) -> tuple[np.ndarray, np.ndarray]:
    """Interpret a shared factor or a pair of electron-specific factors.

    Parameters
    ----------
    values : array-like or pair of array-like
        A shared factor, an array whose leading dimension is two, or an
        explicit pair ``(electron_1, electron_2)``.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray]
        Factors associated with electrons 1 and 2.
    """
    if isinstance(values, (tuple, list)) and len(values) == 2:
        return np.asarray(values[0], dtype=float), np.asarray(values[1], dtype=float)
    array = np.asarray(values, dtype=float)
    if array.ndim > 0 and array.shape[0] == 2:
        return np.asarray(array[0], dtype=float), np.asarray(array[1], dtype=float)
    return array, array


def kappa(
    Teehat: ArrayLike,
    Tdhat: ArrayLike,
    Q: float,
    F: ArrayLike | tuple[ArrayLike, ArrayLike],
    E: ArrayLike | tuple[ArrayLike, ArrayLike],
    nuclear_order: int,
    xi31: float = 0.0,
    xi51: float = 0.0,
) -> FloatArray:
    """Calculate the differential electron angular-correlation coefficient.

    Parameters
    ----------
    Teehat : array-like
        Summed electron kinetic energy divided by Q.
    Tdhat : array-like
        Electron kinetic-energy asymmetry.
    Q : float
        Decay Q value in MeV.
    F : array-like or pair of array-like
        Charge-density factors for the two electrons, shared or separate.
    E : array-like or pair of array-like
        Current-density factors for the two electrons, shared or separate.
    nuclear_order : int
        Nuclear expansion order: 0, 1, or 2.
    xi31, xi51 : float, default=0.0
        Nuclear expansion ratios.

    Returns
    -------
    FloatArray
        Differential angular-correlation coefficient, broadcast over the
        input coordinates.
    """
    teehat, tdhat = np.broadcast_arrays(
        np.asarray(Teehat, dtype=float),
        np.asarray(Tdhat, dtype=float),
    )

    electron_1 = me + 0.5 * Q * teehat * (1.0 + tdhat)
    electron_2 = me + 0.5 * Q * teehat * (1.0 - tdhat)
    neutrino_sum = np.clip(Q * (1.0 - teehat), 0.0, None)
    energy_difference = electron_1 - electron_2

    beta_1 = np.sqrt(np.clip(1.0 - (me / electron_1) ** 2, 0.0, None))
    beta_2 = np.sqrt(np.clip(1.0 - (me / electron_2) ** 2, 0.0, None))
    energy_weight, angular_weight = _shape_weights(
        neutrino_sum,
        energy_difference,
        nuclear_order,
        xi31,
        xi51,
    )

    fermi_1, fermi_2 = _factor_pair(F)
    current_1, current_2 = _factor_pair(E)
    denominator = fermi_1 * fermi_2 * energy_weight

    ratio = np.divide(
        current_1 * current_2 * angular_weight,
        denominator,
        out=np.zeros_like(neutrino_sum, dtype=float),
        where=np.abs(denominator) > np.finfo(float).tiny,
    )

    return -beta_1 * beta_2 * ratio


def dGamma(
    Teehat: ArrayLike,
    Tdhat: ArrayLike,
    gA: float,
    MGT: float,
    Q: float,
    nuclear_order: int,
    xi31: float = 0.0,
    xi51: float = 0.0,
    F: ArrayLike | tuple[ArrayLike, ArrayLike] = 1.0,
    E: ArrayLike | tuple[ArrayLike, ArrayLike] = 1.0,
    y12: ArrayLike = 0.0,
) -> FloatArray:
    """Evaluate the differential 2νββ rate in normalized energy coordinates.

    Parameters
    ----------
    Teehat : array-like
        Summed electron kinetic energy divided by Q.
    Tdhat : array-like
        Electron kinetic-energy asymmetry.
    gA : float
        Axial-vector coupling constant.
    MGT : float
        Leading Gamow-Teller nuclear matrix element.
    Q : float
        Decay Q value in MeV.
    nuclear_order : int
        Nuclear expansion order: 0, 1, or 2.
    xi31, xi51 : float, default=0.0
        Nuclear expansion ratios.
    F, E : array-like or pair of array-like, default=1.0
        Charge- and current-density factors for the two electrons.
    y12 : array-like, default=0.0
        Cosine of the angle between the electron momenta.

    Returns
    -------
    FloatArray
        Differential rate with respect to ``Teehat``, ``Tdhat``, and
        ``y12`` in natural units. Points outside the physical energy domain
        are returned as zero.

    Raises
    ------
    ValueError
        If any ``y12`` value lies outside [-1, 1].
    """
    teehat, tdhat, cosine = np.broadcast_arrays(
        np.asarray(Teehat, dtype=float),
        np.asarray(Tdhat, dtype=float),
        np.asarray(y12, dtype=float),
    )

    if np.any(np.abs(cosine) > 1.0):
        raise ValueError("y12 must lie in [-1, 1].")
    kinetic_1 = 0.5 * Q * teehat * (1.0 + tdhat)
    kinetic_2 = 0.5 * Q * teehat * (1.0 - tdhat)
    electron_1 = kinetic_1 + me
    electron_2 = kinetic_2 + me
    neutrino_sum = np.clip(Q * (1.0 - teehat), 0.0, None)
    energy_difference = electron_1 - electron_2

    beta_1 = np.sqrt(np.clip(1.0 - (me / electron_1) ** 2, 0.0, None))
    beta_2 = np.sqrt(np.clip(1.0 - (me / electron_2) ** 2, 0.0, None))
    base = electron_1**2 * electron_2**2 * beta_1 * beta_2 * neutrino_sum**5 / 30.0

    energy_weight, angular_weight = _shape_weights(
        neutrino_sum,
        energy_difference,
        nuclear_order,
        xi31,
        xi51,
    )
    fermi_1, fermi_2 = _factor_pair(F)
    current_1, current_2 = _factor_pair(E)

    jacobian = Q**2 * teehat
    normalization = np.log(2.0) * gA**4 * MGT**2 * _phase_space_prefactor()

    differential_rate = 0.5 * normalization * jacobian * base
    differential_rate *= (
        fermi_1 * fermi_2 * energy_weight
        - beta_1 * beta_2 * cosine * current_1 * current_2 * angular_weight
    )

    valid = (
        (teehat >= 0.0)
        & (teehat <= 1.0)
        & (np.abs(tdhat) <= 1.0)
        & (kinetic_1 >= 0.0)
        & (kinetic_2 >= 0.0)
    )
    return np.where(valid, differential_rate, 0.0)


def spectrum_G_Tee(
    Teehat: ArrayLike,
    Q: float,
    energy_list: np.ndarray,
    F: np.ndarray,
    nuclear_order: int,
    xi31: float = 0.0,
    xi51: float = 0.0,
    quadrature_order: int = 64,
    E: np.ndarray | None = None,
    radiative: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray] | None = None,
    exchange=None,
    delta0: float = 1.0,
    delta2: float = 1.0,
    kappa_wm: float = 0.0,
    weak_magnetism: bool = False,
) -> dict[str, FloatArray]:
    """Calculate differential G factors and their combined spectrum.

    Parameters
    ----------
    Teehat : array-like
        Requested summed kinetic energies divided by Q.
    Q : float
        Decay Q value in MeV.
    energy_list, F : numpy.ndarray
        Electron kinetic-energy interpolation grid and charge-density factors.
    nuclear_order : int
        Nuclear expansion order: 0, 1, or 2.
    xi31, xi51, delta0, delta2, kappa_wm : float
        Coefficients used to combine the expansion terms into ``"total"``.
        The M component already includes ``kappa_wm``.
    quadrature_order : int, default=64
        Number of Gauss-Legendre nodes for electron-energy asymmetry.
    E : numpy.ndarray, optional
        Current-density factors, required when radiative corrections are enabled.
    radiative : callable or None, default=None
        Optional correction callback with signature
        ``radiative(Ee1, Ee2, y12)``.
    exchange : callable or None, default=None
        Optional atomic-exchange factor with signature ``exchange(T1, T2)``.
    weak_magnetism : bool, default=False
        Include the coefficient-weighted weak-magnetism correction in the
        returned mapping.

    Returns
    -------
    dict[str, FloatArray]
        Differential factors keyed by expansion label, plus ``"total"``.
        Components are factors per MeV; the M component includes
        ``kappa_wm`` and ``"total"`` combines all active contributions.

    Raises
    ------
    ValueError
        If Q is not positive and finite, quadrature order is below 8, or
        radiative corrections are requested without E.
    TypeError
        If ``radiative`` is neither callable nor None.

    Notes
    -----
    The returned component arrays are the differential forms of the factors
    calculated by :func:`GH`. ``"total"`` is their coefficient-weighted sum,
    including the Šimković expansion and weak-magnetism correction.
    """
    if quadrature_order < 8:
        raise ValueError("quadrature_order must be at least 8.")
    if not np.isfinite(Q) or Q <= 0.0:
        raise ValueError("Q must be a positive finite value.")
    if radiative is not None and not callable(radiative):
        raise TypeError("radiative must be a callable or None.")
    if radiative is not None and E is None:
        raise ValueError("E is required when radiative corrections are enabled.")

    labels = _labels(nuclear_order, weak_magnetism=weak_magnetism or kappa_wm != 0.0)
    teehat = np.asarray(Teehat, dtype=float)
    components = {label: np.zeros_like(teehat, dtype=float) for label in labels}
    components["total"] = np.zeros_like(teehat, dtype=float)
    nodes, weights = leggauss(quadrature_order)
    angle_nodes, angle_weights = nodes, weights
    fermi = _interpolator(energy_list, F, "F")
    current = (
        _interpolator(energy_list, E, "E") if radiative is not None and E is not None else None
    )
    coefficients = _coefficients(xi31, xi51, delta0, delta2)
    prefactor = _phase_space_prefactor()

    for index, value in np.ndenumerate(teehat):
        sum_energy = Q * float(value)
        if sum_energy < 2.0 * tolE or sum_energy > Q - tolE:
            continue

        maximum_difference = 1.0 - 2.0 * tolE / sum_energy
        difference = 0.5 * maximum_difference * (nodes + 1.0)
        kinetic_1 = 0.5 * sum_energy * (1.0 + difference)
        kinetic_2 = 0.5 * sum_energy * (1.0 - difference)
        electron_1 = kinetic_1 + me
        electron_2 = kinetic_2 + me
        neutrino_sum = Q - sum_energy
        energy_difference = electron_1 - electron_2
        beta_1 = np.sqrt(np.clip(1.0 - (me / electron_1) ** 2, 0.0, None))
        beta_2 = np.sqrt(np.clip(1.0 - (me / electron_2) ** 2, 0.0, None))
        base = (
            sum_energy
            * electron_1**2
            * electron_2**2
            * beta_1
            * beta_2
            * neutrino_sum**5
            / 30.0
        )
        fermi_pair = fermi(kinetic_1) * fermi(kinetic_2)
        exchange_pair = 1.0 if exchange is None else exchange(kinetic_1, kinetic_2)

        current_pair = None
        radiative_factor = None
        y12 = angle_nodes[None, :]
        if radiative is not None:
            if current is None:
                raise RuntimeError("Current-density interpolation was not initialized.")
            current_pair = current(kinetic_1) * current(kinetic_2)
            radiative_factor = radiative(
                electron_1[:, None],
                electron_2[:, None],
                y12,
            )

        for label in labels:
            if label == "M":
                energy_polynomial = A_wm(electron_1, electron_2, kappa_wm)
                angular_polynomial = np.zeros_like(energy_polynomial)
            else:
                energy_polynomial = tildeIn(neutrino_sum, energy_difference, label)
                if label == "22":
                    i4 = tildeIn(neutrino_sum, energy_difference, "4")
                    angular_polynomial = (5.0 * energy_polynomial - i4) / 3.0
                else:
                    angular_polynomial = energy_polynomial

            if radiative_factor is None:
                weighted_correction = fermi_pair * energy_polynomial
            else:
                if current_pair is None:
                    raise RuntimeError("Current-density interpolation was not initialized.")
                tree_kernel = (fermi_pair * energy_polynomial)[:, None] - y12 * (
                    beta_1 * beta_2 * current_pair * angular_polynomial
                )[:, None]
                weighted_correction = 0.5 * np.sum(
                    tree_kernel * radiative_factor * angle_weights[None, :],
                    axis=1,
                )

            integral = 0.5 * maximum_difference * np.sum(
                weights * base * weighted_correction * exchange_pair
            )
            component = prefactor * integral
            components[label][index] = component
            components["total"][index] += coefficients[label] * component

    return components


def spectrum_Tee(
    Teehat: ArrayLike,
    gA: float,
    MGT: float,
    Q: float,
    energy_list: np.ndarray,
    F: np.ndarray,
    nuclear_order: int,
    xi31: float = 0.0,
    xi51: float = 0.0,
    quadrature_order: int = 64,
    E: np.ndarray | None = None,
    radiative: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray] | None = None,
    exchange = None,
    delta0: float = 1.0,
    delta2: float = 1.0,
    kappa_wm: float = 0.0,
) -> FloatArray:
    """Calculate the spectrum in summed-electron kinetic energy.

    Parameters
    ----------
    Teehat : array-like
        Requested summed kinetic energies divided by Q.
    gA : float
        Axial-vector coupling constant.
    MGT : float
        Leading Gamow-Teller nuclear matrix element.
    Q : float
        Decay Q value in MeV.
    energy_list : numpy.ndarray
        Strictly increasing electron kinetic-energy grid in MeV.
    F : numpy.ndarray
        Charge-density factors on ``energy_list``.
    nuclear_order : int
        Nuclear expansion order: 0, 1, or 2.
    xi31, xi51 : float, default=0.0
        Nuclear expansion ratios.
    quadrature_order : int, default=64
        Number of Gauss-Legendre nodes for electron-energy asymmetry; must
        be at least 8.
    E : numpy.ndarray, optional
        Current-density factors on ``energy_list``. Required when radiative
        corrections are enabled.
    radiative : callable or None, default=None
        Optional correction callback with signature
        ``radiative(Ee1, Ee2, y12)``. When supplied, the electron opening angle
        is integrated in the spectrum calculation.
    delta0, delta2 : float, default=1.0
        Multipliers for the leading/quadratic and linear/fifth-order energy
        contributions, respectively.
    kappa_wm : float, default=0.0
        Weak-magnetism coefficient included in the energy-spectrum weight.

    Returns
    -------
    FloatArray
        Differential rate per unit physical summed kinetic energy, in natural
        units per MeV. The output shape follows ``Teehat``; values outside the
        integration interval are zero.

    Raises
    ------
    ValueError
        If Q is not positive and finite, the quadrature order is below 8,
        radiative corrections are enabled without E, or interpolation data
        are invalid.
    TypeError
        If ``radiative`` is neither callable nor None.
    """
    if quadrature_order < 8:
        raise ValueError("quadrature_order must be at least 8.")
    if not np.isfinite(Q) or Q <= 0.0:
        raise ValueError("Q must be a positive finite value.")
    if radiative is not None and not callable(radiative):
        raise TypeError("radiative must be a callable or None.")
    if radiative is not None and E is None:
        raise ValueError("E is required when radiative corrections are enabled.")

    fermi = _interpolator(energy_list, F, "F")
    teehat = np.asarray(Teehat, dtype=float)
    result = np.zeros_like(teehat, dtype=float)
    nodes, weights = leggauss(quadrature_order)
    angle_nodes, angle_weights = nodes, weights
    current = (
        _interpolator(energy_list, E, "E") if radiative is not None and E is not None else None
    )
    normalization = np.log(2.0) * gA**4 * MGT**2 * _phase_space_prefactor()

    for index, value in np.ndenumerate(teehat):
        sum_energy = Q * float(value)
        if sum_energy < 2.0 * tolE or sum_energy > Q - tolE:
            continue
        maximum_difference = 1.0 - 2.0 * tolE / sum_energy
        difference = 0.5 * maximum_difference * (nodes + 1.0)

        kinetic_1 = 0.5 * sum_energy * (1.0 + difference)
        kinetic_2 = 0.5 * sum_energy * (1.0 - difference)
        electron_1 = kinetic_1 + me
        electron_2 = kinetic_2 + me
        neutrino_sum = Q - sum_energy
        energy_difference = electron_1 - electron_2

        beta_1 = np.sqrt(np.clip(1.0 - (me / electron_1) ** 2, 0.0, None))
        beta_2 = np.sqrt(np.clip(1.0 - (me / electron_2) ** 2, 0.0, None))
        base = electron_1**2 * electron_2**2 * beta_1 * beta_2 * neutrino_sum**5 / 30.0
        energy_weight, angular_weight = _shape_weights(
            neutrino_sum,
            energy_difference,
            nuclear_order,
            xi31,
            xi51,
            delta0=delta0,
            delta2=delta2,
            kappa_wm=kappa_wm,
            electron_1=electron_1,
            electron_2=electron_2,
        )

        fermi_pair = fermi(kinetic_1) * fermi(kinetic_2)

        if radiative is not None:
            if current is None:
                raise RuntimeError("Current-density interpolation was not initialized.")

            current_pair = current(kinetic_1) * current(kinetic_2)
            y12 = angle_nodes[None, :]

            tree_kernel = (fermi_pair * energy_weight)[:, None] - y12 * (
                beta_1 * beta_2 * current_pair * angular_weight
            )[:, None]

            radiative_factor = radiative(
                electron_1[:, None],
                electron_2[:, None],
                y12,
            )

            weighted_correction = 0.5 * np.sum(
                tree_kernel * radiative_factor * angle_weights[None, :],
                axis=1,
            )

        else:
            weighted_correction = fermi_pair * energy_weight

        if exchange is not None:
            weighted_correction = weighted_correction * exchange(kinetic_1, kinetic_2)

        integrand = sum_energy * base * weighted_correction
        integral = 0.5 * maximum_difference * np.sum(weights * integrand)

        result[index] = normalization * integral

    return result


def spectrum_Tdiff(td: float, T: float, cnf: dict[str, object]) -> None:
    """Placeholder for the electron energy-asymmetry spectrum.

    Parameters
    ----------
    td : float
        Electron kinetic-energy asymmetry.
    T : float
        Summed electron kinetic energy in MeV.
    cnf : dict[str, object]
        Calculation configuration.

    Returns
    -------
    None
        The spectrum calculation is not implemented.
    """
    return None


def _combine_factors(
    factors: PhaseSpaceFactors,
    xi31: float,
    xi51: float,
    angular: bool,
    delta0=1.0,
    delta2=1.0,
    kappa_wm=0.0,
) -> float:
    """Combine expansion-labelled integrals into a total G or H factor.

    Parameters
    ----------
    factors : PhaseSpaceFactors
        Factors keyed by expansion label.
    xi31, xi51 : float
        Nuclear expansion ratios.
    angular : bool
        Select angular coefficients for H when true; otherwise use energy
        coefficients for G.
    delta0, delta2 : float, default=1.0
        Energy-spectrum correction multipliers. They do not modify H.
    kappa_wm : float, default=0.0
        Nonzero when ``G`` includes the coefficient-weighted ``"M"`` correction.

    Returns
    -------
    float
        Combined phase-space factor.

    Raises
    ------
    KeyError
        If a required nonzero-coefficient factor is missing.
    """
    if angular:
        xi31_squared = xi31**2
        coefficients = (
            ("0", 1.0),
            ("2", xi31),
            ("22", 5.0 * xi31_squared / 9.0),
            ("4", xi51 + 2.0 * xi31_squared / 9.0),
        )
    else:
        coefficients = tuple(_coefficients(xi31, xi51, delta0, delta2).items())

    order = 2 if ("22" in factors or "4" in factors) else 1 if "2" in factors else 0
    active_labels = set(_labels(order, weak_magnetism=kappa_wm != 0.0))

    total = 0.0
    for label, coefficient in coefficients:
        if label not in active_labels or coefficient == 0.0:
            continue
        if label not in factors:
            raise KeyError(f"Missing phase-space factor '{label}'.")
        total += coefficient * float(factors[label])
    return total


def K_total(
    G: PhaseSpaceFactors,
    H: PhaseSpaceFactors,
    xi31: float = 0.0,
    xi51: float = 0.0,
) -> float:
    """Calculate the integrated electron angular-correlation coefficient.

    Parameters
    ----------
    G : PhaseSpaceFactors
        Energy-spectrum factors.
    H : PhaseSpaceFactors
        Angular-correlation factors.
    xi31, xi51 : float, default=0.0
        Nuclear expansion ratios.

    Returns
    -------
    float
        Negative ratio of the combined H and G factors, ``-H_total/G_total``.

    Raises
    ------
    ZeroDivisionError
        If the combined G factor is zero.
    KeyError
        If a required phase-space factor is missing.
    """
    denominator = _combine_factors(G, xi31, xi51, angular=False)
    numerator = _combine_factors(H, xi31, xi51, angular=True)

    if denominator == 0.0:
        raise ZeroDivisionError("The total G phase-space factor is zero.")
    return float(-numerator / denominator)


def decay_rate(
    G: PhaseSpaceFactors,
    gA: float,
    MGT: float,
    xi31: float = 0.0,
    xi51: float = 0.0,
    delta0: float = 1.0,
    delta2: float = 1.0,
    kappa_wm: float = 0.0,
) -> float:
    """Calculate the total 2νββ decay rate.

    Parameters
    ----------
    G : PhaseSpaceFactors
        Energy-spectrum phase-space integrals.
    gA : float
        Axial-vector coupling constant.
    MGT : float
        Leading Gamow-Teller nuclear matrix element.
    xi31, xi51 : float, default=0.0
        Nuclear expansion ratios.
    delta0, delta2 : float, default=1.0
        Multipliers for the leading/quadratic and linear/fifth-order energy
        contributions, respectively.
    kappa_wm : float, default=0.0
        Nonzero when ``G`` includes the coefficient-weighted ``"M"`` correction.

    Returns
    -------
    float
        Total rate in natural units (MeV).

    Raises
    ------
    ValueError
        If the computed rate is not positive and finite.
    KeyError
        If a required phase-space factor is missing.
    """
    total_factor = _combine_factors(
        G, xi31, xi51, angular=False, delta0=delta0, delta2=delta2, kappa_wm=kappa_wm
    )
    rate = np.log(2.0) * gA**4 * MGT**2 * total_factor

    return float(rate)


def half_life(decay_rate: float) -> float:
    """Convert a natural-unit decay rate to a half-life in years.

    Parameters
    ----------
    decay_rate : float
        Decay rate in MeV.

    Returns
    -------
    float
        Half-life in years.

    Raises
    ------
    ValueError
        If ``decay_rate`` is not positive and finite.
    """
    if not np.isfinite(decay_rate) or decay_rate <= 0.0:
        raise ValueError("decay_rate must be positive and finite.")
    return float(np.log(2.0) * hbar * sectoyr / decay_rate)
