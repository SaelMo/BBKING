"""Phase-space integrations and differential observables for 2nu beta beta decay."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import TypeAlias

import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.typing import ArrayLike, NDArray
from scipy.interpolate import CubicSpline

from helpers.constants import Gbeta, hbar, me, sectoyr, tolE

FloatArray: TypeAlias = NDArray[np.float64]
PhaseSpaceFactors: TypeAlias = dict[str, float]


def tildeIn(a: ArrayLike, b: ArrayLike, n: str) -> FloatArray:
    """
    Evaluate a neutrino-energy-integrated polynomial in the Šimković expansion.

    Parameters
    ----------
    a : ArrayLike
        Total neutrino energy in MeV.
    b : ArrayLike
        Difference between the total electron energies in MeV.
    n : {"0", "2", "22", "4"}
        Label of the expansion polynomial.

    Returns
    -------
    FloatArray
        Dimensionless polynomial values with the broadcast shape of `a` and
        `b`.

    Raises
    ------
    ValueError
        If `n` is not a supported expansion label.

    References
    ----------
    Šimković et al., Phys. Rev. C 97, 034315 (2018).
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


def _labels(order: int, weak_magnetism: bool =False) -> tuple[str, ...]:
    """
    Return the phase-space-factor labels required at a nuclear expansion order.

    Parameters
    ----------
    order : int
        Nuclear expansion order. Supported values are 0, 1, and 2.
    weak_magnetism : bool, default=False
        If true, include the additional weak-magnetism label ``"M"``.

    Returns
    -------
    tuple[str, ...]
        Labels required at the requested order:

        - `("0",)` for order 0;
        - `("0", "2")` for order 1;
        - `("0", "2", "22", "4")` for order 2.

    Raises
    ------
    ValueError
        If `order` is not an integer in {0, 1, 2}.
    """
    if isinstance(order, bool) or order not in (0, 1, 2):
        raise ValueError("nuclear order must be 0, 1, or 2.")
    labels = {0: ("0",), 1: ("0", "2"), 2: ("0", "2", "22", "4")}[order]
    return labels + ("M",) if weak_magnetism else labels


def _phase_space_prefactor() -> float:
    """
    Return the common two-neutrino double-beta-decay phase-space prefactor.

    Returns
    -------
    float
        Common phase-space normalisation factor in natural MeV units.

    Notes
    -----
    The prefactor contains the electron mass, weak coupling constant, and
    numerical factors common to the G and H phase-space integrals.
    """
    return float(me * (Gbeta * me**2) ** 4 / (8.0 * np.pi**7 * np.log(2.0) * me**11))


def electron_factor_grid(
    output_energy: ArrayLike,
    Q: float,
    points: int = 800,
) -> FloatArray:
    """Construct a threshold-resolving electron kinetic-energy grid.

    Parameters
    ----------
    output_energy : ArrayLike
        Configured spectrum output energies in MeV.
    Q : float
        Decay Q value in MeV.
    points : int, default=800
        Number of logarithmically spaced electron energies.

    Returns
    -------
    FloatArray
        Sorted, unique electron energies, starting at ``tolE``.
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
    """
    Construct a bounded cubic-spline interpolator for an electron factor.

    Parameters
    ----------
    energy_list : numpy.ndarray
        Strictly increasing kinetic-electron-energy grid in MeV.
    values : numpy.ndarray
        Factor values tabulated on `energy_list`.
    name : str
        Name of the factor used in validation error messages.

    Returns
    -------
    collections.abc.Callable
        Function accepting scalar or array-like kinetic energies in MeV and
        returning interpolated factor values.

    Raises
    ------
    ValueError
        If the energy and factor arrays have incompatible lengths, contain
        fewer than two points, contain non-finite values, or if the energy
        grid is not strictly increasing.

    Notes
    -----
    Extrapolation is not permitted. Energies outside the tabulated interval,
    apart from floating-point endpoint round-off, raise `ValueError`.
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
) -> float:
    """
    Integrate one two-neutrino double-beta-decay G or H phase-space factor.

    Parameters
    ----------
    Q : float
        Double-beta-decay Q value in MeV.
    label : {"0", "2", "22", "4", "M"}
        Label of the nuclear-expansion polynomial. ``"M"`` selects the
        weak-magnetism kernel.
    fermi : Callable
        Interpolator for the charge-density electron factor.
    current : Callable
        Interpolator for the current-density electron factor.
    angular : bool
        If `False`, calculate a G factor. If `True`, calculate an H factor.
    quadrature_order : int
        Number of Gauss-Legendre nodes used for each integration variable.
    radiative : Callable or None
        Radiative correction factor with signature
        ``radiative(Ee1, Ee2, y12)``. When None, evaluate the tree-level
        G or H phase-space integrand.

    Returns
    -------
    float
        Integrated phase-space factor.

    Raises
    ------
    ValueError
        If `quadrature_order` is smaller than 8 or if `Q` is incompatible
        with the configured endpoint tolerance.

    Notes
    -----
    The integration uses Gauss-Legendre quadrature over the summed electron
    kinetic energy and the electron-energy asymmetry.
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
        energy_polynomial = _wm_kernel(electron_1, electron_2)
        angular_polynomial = np.zeros_like(energy_polynomial)
    else:
        energy_polynomial = tildeIn(
            neutrino_sum, energy_difference, label
        )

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
            raise NotImplementedError(
                "Radiatively corrected H factors are not yet implemented."
            )

        y12 = nodes[None, None, :]
        y12_weights = weights[None, None, :]

        tree_kernel = (
            (fermi_pair * energy_polynomial)[:, :, None]
            - y12
            * (
                beta_1 * beta_2 * current_pair * angular_polynomial
            )[:, :, None]
        )

        radiative_factor = radiative(
            electron_1[:, :, None],
            electron_2[:, :, None],
            y12,
        )

        correction = 0.5 * np.sum(
            y12_weights * tree_kernel * radiative_factor,
            axis=2,
        )

    integrand = sum_energy[:, None] * base * correction

    prefactor = _phase_space_prefactor()
    integrated = prefactor * np.sum(
        integrand * difference_weights * sum_weights[:, None]
    )
    return float(integrated)


def GH(
    energy_list: np.ndarray,
    Q: float,
    F: np.ndarray,
    E: np.ndarray,
    order: int,
    output_mode: Sequence[str] | str,
    radiative: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray] | None,
    weak_magnetism: bool = False,
    quadrature_order: int = 64,
) -> tuple[PhaseSpaceFactors, PhaseSpaceFactors]:
    """
    Compute two-neutrino double-beta-decay G and H phase-space factors.

    Parameters
    ----------
    energy_list : numpy.ndarray
        Strictly increasing kinetic-electron-energy grid in MeV.
    Q : float
        Double-beta-decay Q value in MeV.
    F : numpy.ndarray
        Charge-density electron factors evaluated on `energy_list`.
    E : numpy.ndarray
        Current-density electron factors evaluated on `energy_list`.
    order : int
        Nuclear expansion order: 0, 1, or 2.
    output_mode : Sequence[str] or str
        Requested observables. H factors are calculated when this contains
        `"ang_cor"` or `"dGamma/dTe1dTe2dy12"`.
    radiative : Callable or None
        Radiative correction factor with signature
        ``radiative(Ee1, Ee2, y12)``. It returns

        gV^4 + alpha * gSirlin(Ee1, Ee2, y12) / (2 * pi).

        When None, the tree-level phase-space factors are calculated.
    weak_magnetism : bool, default=False
        If true, include the additional weak-magnetism phase-space factor
        under the `"M"` label.
    quadrature_order : int, default=64
        Number of Gauss-Legendre nodes used for each integration variable.

    Returns
    -------
    G : PhaseSpaceFactors
        Energy-spectrum phase-space factors, keyed by `"0"`, `"2"`, `"22"`,
        and `"4"` as required by `order`; includes `"M"` when
        `weak_magnetism` is true.
    H : PhaseSpaceFactors
        Angular-correlation phase-space factors. An empty dictionary is
        returned when no angular observable is requested.

    Raises
    ------
    ValueError
        If `Q` is not positive and finite, or if the input energy grid or
        factors are invalid.
    NotImplementedError
        If radiative corrections are requested for integrated angular
        observables.

    References
    ----------
    Šimković et al., Phys. Rev. C 97, 034315 (2018).
    """
    if not np.isfinite(Q) or Q <= 0.0:
        raise ValueError("Q must be a positive finite value.")

    if radiative is not None and not callable(radiative):
        raise TypeError("radiative must be a callable or None.")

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
            )
            for label in _labels(order)
        }
        if need_h
        else {}
    )

    return G, H

def _coefficients(xi31, xi51, delta0, delta2, kappa_wm):
    """Return the energy-spectrum coefficients for each expansion factor."""
    x2 = xi31**2
    return {
        "0": delta0,
        "2": delta2 * xi31,
        "22": delta0 * x2 / 3.0,
        "4": delta2 * xi51 + delta0 * x2 / 3.0,
        "M": kappa_wm,                      # 2 gM / (3 mN gA), 0 if WM is off
    }

def _wm_kernel(electron_1, electron_2):
    """Return the energy-dependent weak-magnetism kernel for two electrons."""
    return (electron_1 + electron_2) * (2 * electron_1 * electron_2 - me**2) / (electron_1 * electron_2)

def _shape_weights(
    neutrino_sum: ArrayLike,
    energy_difference: ArrayLike,
    nuclear_order: int,
    xi31: float,
    xi51: float,
    delta0=1.0, delta2=1.0, kappa_wm=0.0, electron_1=None, electron_2=None
) -> tuple[FloatArray, FloatArray]:
    """
    Calculate nuclear-expansion weights for energy and angular observables.

    Parameters
    ----------
    neutrino_sum : ArrayLike
        Total neutrino energy in MeV.
    energy_difference : ArrayLike
        Difference between the total electron energies in MeV.
    xi31 : float
        Nuclear ratio associated with the first higher-order correction.
    xi51 : float
        Nuclear ratio associated with the next higher-order correction.
    delta0 : float, default=1.0
        Multiplicative shift applied to the leading and quadratic-order terms.
    delta2 : float, default=1.0
        Multiplicative shift applied to the linear and fifth-order terms.
    kappa_wm : float, default=0.0
        Weak-magnetism coefficient. A nonzero value adds the weak-magnetism
        kernel using ``electron_1`` and ``electron_2``.
    electron_1, electron_2 : ArrayLike, optional
        Total electron energies in MeV, required when ``kappa_wm`` is
        nonzero.

    Returns
    -------
    energy_weight : FloatArray
        Nuclear-expansion weight for energy-spectrum observables.
    angular_weight : FloatArray
        Nuclear-expansion weight for angular-correlation observables.
    """
    i2 = tildeIn(neutrino_sum, energy_difference, "2")
    i22 = tildeIn(neutrino_sum, energy_difference, "22")
    i4 = tildeIn(neutrino_sum, energy_difference, "4")

    c = _coefficients(xi31, xi51, delta0, delta2, kappa_wm)

    active_labels = set(_labels(nuclear_order))
    for label in ("0", "2", "22", "4"):
        if label not in active_labels:
            c[label] = 0.0
    energy_weight = c["0"] + c["2"] * i2 + c["22"] * i22 + c["4"] * i4
    if kappa_wm != 0.0:
        energy_weight = energy_weight + c["M"] * _wm_kernel(electron_1, electron_2)

    angular_weight = (
        c["0"]
        + c["2"] * i2
        + c["22"] * (5.0 * i22 - i4) / 3.0
        + c["4"] * i4
    )

    return energy_weight, angular_weight


def _factor_pair(
    values: ArrayLike | tuple[ArrayLike, ArrayLike],
) -> tuple[np.ndarray, np.ndarray]:
    """
    Convert shared or electron-specific factors into an electron-factor pair.

    Parameters
    ----------
    values : ArrayLike or tuple[ArrayLike, ArrayLike]
        A factor shared by both electrons, an array with leading dimension
        two, or an explicit `(electron_1, electron_2)` pair.

    Returns
    -------
    electron_1 : numpy.ndarray
        Factor associated with the first electron.
    electron_2 : numpy.ndarray
        Factor associated with the second electron.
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
    """
    Calculate the differential electron angular-correlation coefficient.

    Parameters
    ----------
    Teehat : ArrayLike
        Summed electron kinetic energy divided by `Q`.
    Tdhat : ArrayLike
        Electron kinetic-energy asymmetry.
    Q : float
        Double-beta-decay Q value in MeV.
    F : ArrayLike or tuple[ArrayLike, ArrayLike]
        Charge-density factors for one shared factor or for the two electrons.
    E : ArrayLike or tuple[ArrayLike, ArrayLike]
        Current-density factors for one shared factor or for the two electrons.
    xi31 : float, default=0.0
        Nuclear ratio associated with the first higher-order correction.
    xi51 : float, default=0.0
        Nuclear ratio associated with the next higher-order correction.

    Returns
    -------
    FloatArray
        Differential angular-correlation coefficient.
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
    """
    Calculate the differential two-neutrino double-beta-decay rate.

    Parameters
    ----------
    Teehat : ArrayLike
        Summed electron kinetic energy divided by `Q`.
    Tdhat : ArrayLike
        Electron kinetic-energy asymmetry.
    gA : float
        Axial-vector coupling constant.
    MGT : float
        Leading Gamow-Teller nuclear matrix element.
    Q : float
        Double-beta-decay Q value in MeV.
    xi31 : float, default=0.0
        Nuclear ratio associated with the first higher-order correction.
    xi51 : float, default=0.0
        Nuclear ratio associated with the next higher-order correction.
    F : ArrayLike or tuple[ArrayLike, ArrayLike], default=1.0
        Charge-density electron factors.
    E : ArrayLike or tuple[ArrayLike, ArrayLike], default=1.0
        Current-density electron factors.
    y12 : ArrayLike, default=0.0
        Cosine of the opening angle between the two electron momenta.

    Returns
    -------
    FloatArray
        Differential rate with respect to `Teehat`, `Tdhat`, and `y12`, in
        natural MeV units.

    Raises
    ------
    ValueError
        If any value of `y12` lies outside the interval [-1, 1].

    Notes
    -----
    Values outside the physical kinematic region are returned as zero.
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
    delta0: float = 1.0,
    delta2: float = 1.0,
    kappa_wm: float = 0.0,
) -> FloatArray:
    """
    Calculate the summed-electron kinetic-energy spectrum.

    Parameters
    ----------
    Teehat : ArrayLike
        Summed electron kinetic energy divided by `Q`.
    gA : float
        Axial-vector coupling constant.
    MGT : float
        Leading Gamow-Teller nuclear matrix element.
    Q : float
        Double-beta-decay Q value in MeV.
    energy_list : numpy.ndarray
        Strictly increasing kinetic-electron-energy grid in MeV.
    F : numpy.ndarray
        Charge-density electron factors evaluated on `energy_list`.
    xi31 : float, default=0.0
        Nuclear ratio associated with the first higher-order correction.
    xi51 : float, default=0.0
        Nuclear ratio associated with the next higher-order correction.
    quadrature_order : int, default=64
        Number of Gauss-Legendre nodes used to integrate over the
        kinetic-energy asymmetry.
    E : numpy.ndarray, optional
        Current-density electron factors evaluated on `energy_list`. Required
        when radiative corrections are enabled.
    radiative : Callable or None, default=None
        Radiative correction factor with signature
        ``radiative(Ee1, Ee2, y12)``. The correction multiplies the
        spectrum kernel at the requested expansion order.
    delta0 : float, default=1.0
        Multiplicative shift applied to the leading and quadratic-order
        energy-spectrum contributions.
    delta2 : float, default=1.0
        Multiplicative shift applied to the linear and fifth-order
        energy-spectrum contributions.
    kappa_wm : float, default=0.0
        Weak-magnetism coefficient. A nonzero value adds the
        weak-magnetism contribution to the spectrum.

    Returns
    -------
    FloatArray
        Differential decay-rate spectrum with respect to the physical summed
        electron kinetic energy, in natural units per MeV.

    Raises
    ------
    ValueError
        If `quadrature_order` is smaller than 8, if `E` is missing while
        radiative corrections are enabled, or if the interpolation data are
        invalid.
    TypeError
        If `radiative` is neither callable nor None.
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

            tree_kernel = ((fermi_pair * energy_weight)[:,None]
                            - y12 
                            * (beta_1 * beta_2 * current_pair * angular_weight)[:,None])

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

        integrand = sum_energy * base * weighted_correction
        integral = 0.5 * maximum_difference * np.sum(weights * integrand)

        result[index] = normalization * integral

    return result


def spectrum_Tdiff(td: float, T: float, cnf: dict[str, object]) -> None:
    """
    Placeholder for the electron kinetic-energy-asymmetry spectrum.

    Parameters
    ----------
    td : float
        Electron kinetic-energy asymmetry.
    T : float
        Summed electron kinetic energy in MeV.
    cnf : dict[str, object]
        Validated BBKING configuration dictionary.

    Returns
    -------
    None
        This function is not implemented yet.

    Notes
    -----
    The function is retained as a placeholder for the public spectrum API.
    """
    return None


def _combine_factors(
    factors: PhaseSpaceFactors,
    xi31: float,
    xi51: float,
    angular: bool,
    delta0=1.0, delta2=1.0, kappa_wm=0.0
) -> float:
    """
    Combine expansion phase-space factors into a total G or H factor.

    Parameters
    ----------
    factors : PhaseSpaceFactors
        Phase-space factors keyed by their expansion labels.
    xi31 : float
        Nuclear ratio associated with the first higher-order correction.
    xi51 : float
        Nuclear ratio associated with the next higher-order correction.
    angular : bool
        If `False`, use energy-spectrum coefficients. If `True`, use
        angular-correlation coefficients.
    delta0 : float, default=1.0
        Leading contribution correction multiplier, used for energy
        observables.
    delta2 : float, default=1.0
        Higher-order correction multiplier, used for energy observables.
    kappa_wm : float, default=0.0
        Weak-magnetism coefficient, used for energy observables.

    Returns
    -------
    float
        Total expansion-corrected phase-space factor.

    Raises
    ------
    KeyError
        If a non-zero expansion coefficient requires a factor that is absent
        from `factors`.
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
        coefficients = tuple(_coefficients(xi31, xi51, delta0, delta2, kappa_wm).items())

    order = (
        2 if ("22" in factors or "4" in factors)
        else 1 if "2" in factors
        else 0
    )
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
    """
    Calculate the integrated electron angular-correlation coefficient.

    Parameters
    ----------
    G : PhaseSpaceFactors
        Energy-spectrum phase-space factors.
    H : PhaseSpaceFactors
        Angular-correlation phase-space factors.
    xi31 : float, default=0.0
        Nuclear ratio associated with the first higher-order correction.
    xi51 : float, default=0.0
        Nuclear ratio associated with the next higher-order correction.

    Returns
    -------
    float
        Integrated electron angular-correlation coefficient.

    Raises
    ------
    ZeroDivisionError
        If the total energy-spectrum phase-space factor is zero.
    KeyError
        If a required phase-space factor is absent.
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
    """
    Calculate the total two-neutrino double-beta-decay rate.

    Parameters
    ----------
    G : PhaseSpaceFactors
        Energy-spectrum phase-space factors.
    gA : float
        Axial-vector coupling constant.
    MGT : float
        Leading Gamow-Teller nuclear matrix element.
    xi31 : float, default=0.0
        Nuclear ratio associated with the first higher-order correction.
    xi51 : float, default=0.0
        Nuclear ratio associated with the next higher-order correction.
    delta0 : float, default=1.0
        Leading contribution correction multiplier.
    delta2 : float, default=1.0
        Higher-order contribution correction multiplier.
    kappa_wm : float, default=0.0
        Weak-magnetism coefficient.

    Returns
    -------
    float
        Total decay rate in natural MeV units.

    Raises
    ------
    ValueError
        If the calculated decay rate is not positive and finite.
    KeyError
        If a required phase-space factor is absent.
    """
    total_factor = _combine_factors(G, xi31, xi51, angular=False, delta0=delta0, delta2=delta2, kappa_wm=kappa_wm)
    rate = np.log(2.0) * gA**4 * MGT**2 * total_factor

    if not np.isfinite(rate) or rate <= 0.0:
        raise ValueError("Calculated decay rate is not positive and finite.")
    return float(rate)


def half_life(decay_rate: float) -> float:
    """
    Convert a decay rate in natural units to a half-life in years.

    Parameters
    ----------
    decay_rate : float
        Total decay rate in natural MeV units.

    Returns
    -------
    float
        Half-life in years.

    Raises
    ------
    ValueError
        If `decay_rate` is not positive and finite.
    """
    if not np.isfinite(decay_rate) or decay_rate <= 0.0:
        raise ValueError("decay_rate must be positive and finite.")
    return float(np.log(2.0) * hbar * sectoyr / decay_rate)
