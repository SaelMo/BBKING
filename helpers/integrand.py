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
    Goal:
        Return the neutrino-energy-integrated polynomial for a given
        Šimković expansion order.
    Input:
        a -> total neutrino energy [MeV].
        b -> electron-energy difference [MeV].
        n -> expansion label: "0", "2", "22", or "4".
    Output:
        Dimensionless polynomial values.
    Source:
        Šimković et al., Phys. Rev. C 97, 034315 (2018).
    """
    a_array, b_array = np.broadcast_arrays(
        np.asarray(a, dtype=float),
        np.asarray(b, dtype=float),
    )

    if n == "0":
        return np.ones_like(a_array, dtype=float)
    if n == "2":
        return (a_array**2 + 7.0 * b_array**2) / (14.0 * (2.0 * me) ** 2)
    if n == "22":
        return (
            a_array**4
            - 6.0 * a_array**2 * b_array**2
            + 21.0 * b_array**4
        ) / (336.0 * (2.0 * me) ** 4)
    if n == "4":
        return (
            a_array**4
            + 18.0 * a_array**2 * b_array**2
            + 21.0 * b_array**4
        ) / (168.0 * (2.0 * me) ** 4)

    raise ValueError("n must be one of: '0', '2', '22', or '4'.")


def _labels(order: int) -> tuple[str, ...]:
    """
    Goal:
        Return the phase-space labels required by a nuclear expansion order.
    Input:
        order -> Šimković expansion order.
    Output:
        Tuple of requested phase-space labels.
    """
    if isinstance(order, bool) or order not in (0, 1, 2):
        raise ValueError("nuclear order must be 0, 1, or 2.")

    if order == 0:
        return ("0",)
    if order == 1:
        return ("0", "2")
    return ("0", "2", "22", "4")


def _phase_space_prefactor() -> float:
    """
    Goal:
        Return the common 2νββ phase-space normalisation factor.
    Input:
        None.
    Output:
        Phase-space prefactor in natural MeV units.
    """
    return float(
        me * (Gbeta * me**2) ** 4 / (8.0 * np.pi**7 * np.log(2.0) * me**11)
    )


def _interpolator(
    energy_list: np.ndarray,
    values: np.ndarray,
    name: str,
) -> Callable[[ArrayLike], FloatArray]:
    """
    Goal:
        Build a bounded cubic-spline interpolator for electromagnetic factors.
    Input:
        energy_list -> kinetic-electron-energy grid [MeV].
        values -> factor values on the energy grid.
        name -> factor name used in validation messages.
    Output:
        Callable returning interpolated factor values.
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
        Goal:
            Evaluate the bounded electromagnetic-factor interpolation.
        Input:
            kinetic_energy -> electron kinetic energy or array [MeV].
        Output:
            Interpolated factor values.
        """
        kinetic = np.asarray(kinetic_energy, dtype=float)

        if np.any(kinetic < lower - tolerance) or np.any(kinetic > upper + tolerance):
            raise ValueError(
                f"{name} was requested outside its tabulated range "
                f"[{lower:.6g}, {upper:.6g}] MeV."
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
    return_spectrum: bool = False,
) -> float:
    """
    Goal:
        Integrate one G or H phase-space factor with Gauss-Legendre quadrature.
    Input:
        Q -> decay Q value [MeV].
        label -> polynomial label.
        fermi -> charge-density Fermi-factor interpolator.
        current -> current-density Fermi-factor interpolator.
        angular -> whether to calculate an H factor.
        quadrature_order -> nodes per integration dimension.
    Output:
        Integrated phase-space factor.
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

    base = (
        electron_1**2
        * electron_2**2
        * beta_1
        * beta_2
        * neutrino_sum**5
        / 30.0
    )

    if angular:
        correction = beta_1 * beta_2 * current(kinetic_1) * current(kinetic_2)
    else:
        correction = fermi(kinetic_1) * fermi(kinetic_2)

    integrand = sum_energy[:, None] * base * correction
    integrand *= tildeIn(neutrino_sum, energy_difference, label)

    integration_weights = sum_weights[:, None] * difference_weights
    if return_spectrum:
        spectrum = _phase_space_prefactor() * np.sum(integrand * difference_weights,axis=1)
        return sum_energy, spectrum
    else:
        return float(_phase_space_prefactor() * np.sum(integrand * integration_weights))


def GH(
    energy_list: np.ndarray,
    Q: float,
    F: np.ndarray,
    E: np.ndarray,
    order: int,
    output_mode: Sequence[str] | str,
    quadrature_order: int = 64,
) -> tuple[PhaseSpaceFactors, PhaseSpaceFactors]:
    """
    Goal:
        Compute 2νββ G and, when requested, H phase-space factors.
    Input:
        energy_list -> kinetic-electron-energy grid [MeV].
        Q -> decay Q value [MeV].
        F -> charge-density Fermi function.
        E -> current-density Fermi function.
        order -> nuclear expansion order.
        output_mode -> requested observable names.
        quadrature_order -> Gauss-Legendre nodes per dimension.
    Output:
        G -> energy-spectrum phase-space factors keyed by "0", "2", "22", "4".
        H -> angular-correlation phase-space factors, or an empty dictionary.
    Source:
        Šimković et al., Phys. Rev. C 97, 034315 (2018).
    """
    if not np.isfinite(Q) or Q <= 0.0:
        raise ValueError("Q must be a positive finite value.")

    modes = {output_mode} if isinstance(output_mode, str) else set(output_mode)
    labels = _labels(order)
    fermi = _interpolator(energy_list, F, "F")
    current = _interpolator(energy_list, E, "E")

    G = {
        label: _phase_space_integral(
            Q,
            label,
            fermi,
            current,
            angular=False,
            quadrature_order=quadrature_order,
        )
        for label in labels
    }

    need_h = bool({"ang_cor", "dGamma/dTe1dTe2dy12"} & modes)
    H = (
        {
            label: _phase_space_integral(
                Q,
                label,
                fermi,
                current,
                angular=True,
                quadrature_order=quadrature_order,
            )
            for label in labels
        }
        if need_h
        else {}
    )

    return G, H


def _shape_weights(
    neutrino_sum: ArrayLike,
    energy_difference: ArrayLike,
    xi31: float,
    xi51: float,
) -> tuple[FloatArray, FloatArray]:
    """
    Goal:
        Return energy and angular nuclear-shape weights.
    Input:
        neutrino_sum -> total neutrino energy [MeV].
        energy_difference -> electron-energy difference [MeV].
        xi31 -> ξ31 nuclear ratio.
        xi51 -> ξ51 nuclear ratio.
    Output:
        Tuple containing the A and B expansion weights.
    """
    i2 = tildeIn(neutrino_sum, energy_difference, "2")
    i22 = tildeIn(neutrino_sum, energy_difference, "22")
    i4 = tildeIn(neutrino_sum, energy_difference, "4")
    xi31_squared = xi31**2

    energy_weight = (
        1.0
        + xi31 * i2
        + xi31_squared * i22 / 3.0
        + (xi51 + xi31_squared / 3.0) * i4
    )
    angular_weight = (
        1.0
        + xi31 * i2
        + 5.0 * xi31_squared * i22 / 9.0
        + (xi51 + 2.0 * xi31_squared / 9.0) * i4
    )

    return energy_weight, angular_weight


def _factor_pair(
    values: ArrayLike | tuple[ArrayLike, ArrayLike],
) -> tuple[np.ndarray, np.ndarray]:
    """
    Goal:
        Convert one shared factor or a factor pair into electron-one/two values.
    Input:
        values -> one factor array or a two-element electron-factor pair.
    Output:
        Tuple containing factors for electron one and electron two.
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
    xi31: float = 0.0,
    xi51: float = 0.0,
) -> FloatArray:
    """
    Goal:
        Compute the differential electron angular-correlation coefficient κ.
    Input:
        Teehat -> normalized summed kinetic energy.
        Tdhat -> normalized kinetic-energy asymmetry.
        Q -> decay Q value [MeV].
        F -> charge-density factors evaluated for the two electrons.
        E -> current-density factors evaluated for the two electrons.
        xi31 -> ξ31 nuclear ratio.
        xi51 -> ξ51 nuclear ratio.
    Output:
        Angular-correlation coefficient κ(Teehat, Tdhat).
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
    xi31: float = 0.0,
    xi51: float = 0.0,
    F: ArrayLike | tuple[ArrayLike, ArrayLike] = 1.0,
    E: ArrayLike | tuple[ArrayLike, ArrayLike] = 1.0,
    y12: ArrayLike = 0.0,
) -> FloatArray:
    """
    Goal:
        Compute d³Γ/(dTeehat dTdhat dy12) for 2νββ decay.
    Input:
        Teehat -> normalized summed kinetic energy.
        Tdhat -> normalized kinetic-energy asymmetry.
        gA -> axial-vector coupling.
        MGT -> leading Gamow-Teller matrix element.
        Q -> decay Q value [MeV].
        xi31 -> ξ31 nuclear ratio.
        xi51 -> ξ51 nuclear ratio.
        F -> charge-density factors evaluated for the two electrons.
        E -> current-density factors evaluated for the two electrons.
        y12 -> cosine of the electron opening angle.
    Output:
        Differential decay rate in natural MeV units.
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
    base = (
        electron_1**2
        * electron_2**2
        * beta_1
        * beta_2
        * neutrino_sum**5
        / 30.0
    )

    energy_weight, angular_weight = _shape_weights(
        neutrino_sum,
        energy_difference,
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
        - cosine
        * beta_1
        * beta_2
        * current_1
        * current_2
        * angular_weight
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
    xi31: float = 0.0,
    xi51: float = 0.0,
    quadrature_order: int = 64,
) -> FloatArray:
    """
    Goal:
        Compute the summed-electron kinetic-energy spectrum dΓ/dTee.
    Input:
        Teehat -> normalized summed kinetic energy.
        gA -> axial-vector coupling.
        MGT -> leading Gamow-Teller matrix element.
        Q -> decay Q value [MeV].
        energy_list -> Fermi-function kinetic-energy grid [MeV].
        F -> charge-density Fermi function.
        xi31 -> ξ31 nuclear ratio.
        xi51 -> ξ51 nuclear ratio.
        quadrature_order -> Gauss-Legendre nodes for Tdhat integration.
    Output:
        Spectrum values in natural units per MeV.
    """
    if quadrature_order < 8:
        raise ValueError("quadrature_order must be at least 8.")

    fermi = _interpolator(energy_list, F, "F")
    teehat = np.asarray(Teehat, dtype=float)
    result = np.zeros_like(teehat, dtype=float)
    nodes, weights = leggauss(quadrature_order)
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
        base = (
            electron_1**2
            * electron_2**2
            * beta_1
            * beta_2
            * neutrino_sum**5
            / 30.0
        )
        energy_weight, _ = _shape_weights(
            neutrino_sum,
            energy_difference,
            xi31,
            xi51,
        )

        integrand = sum_energy * base * fermi(kinetic_1) * fermi(kinetic_2)
        integrand *= energy_weight
        integral = 0.5 * maximum_difference * np.sum(weights * integrand)

        result[index] = normalization * integral / Q

    return result


def spectrum_Tdiff(td: float, T: float, cnf: dict[str, object]) -> None:
    """
    Goal:
        Reserve the differential-energy-asymmetry spectrum API.
    Input:
        td -> kinetic-energy asymmetry.
        T -> summed kinetic energy [MeV].
        cnf -> validated configuration dictionary.
    Output:
        None.
    """
    return None


def _combine_factors(
    factors: PhaseSpaceFactors,
    xi31: float,
    xi51: float,
    angular: bool,
) -> float:
    """
    Goal:
        Combine expansion phase-space factors into one total factor.
    Input:
        factors -> G or H factors keyed by expansion label.
        xi31 -> ξ31 nuclear ratio.
        xi51 -> ξ51 nuclear ratio.
        angular -> select angular B coefficients when true.
    Output:
        Combined phase-space factor.
    """
    xi31_squared = xi31**2
    coefficients = (
        ("0", 1.0),
        ("2", xi31),
        ("22", 5.0 * xi31_squared / 9.0 if angular else xi31_squared / 3.0),
        (
            "4",
            xi51 + 2.0 * xi31_squared / 9.0
            if angular
            else xi51 + xi31_squared / 3.0,
        ),
    )

    total = 0.0
    for label, coefficient in coefficients:
        if coefficient == 0.0:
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
    Goal:
        Compute the integrated electron angular-correlation coefficient.
    Input:
        G -> energy-spectrum phase-space factors.
        H -> angular-correlation phase-space factors.
        xi31 -> ξ31 nuclear ratio.
        xi51 -> ξ51 nuclear ratio.
    Output:
        Integrated angular-correlation coefficient K.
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
) -> float:
    """
    Goal:
        Compute the total 2νββ decay rate.
    Input:
        G -> energy-spectrum phase-space factors.
        gA -> axial-vector coupling.
        MGT -> leading Gamow-Teller matrix element.
        xi31 -> ξ31 nuclear ratio.
        xi51 -> ξ51 nuclear ratio.
    Output:
        Total decay rate in natural MeV units.
    """
    total_factor = _combine_factors(G, xi31, xi51, angular=False)
    rate = np.log(2.0) * gA**4 * MGT**2 * total_factor

    if not np.isfinite(rate) or rate <= 0.0:
        raise ValueError("Calculated decay rate is not positive and finite.")

    return float(rate)


def half_life(decay_rate: float) -> float:
    """
    Goal:
        Convert a decay rate in natural units into a half-life in years.
    Input:
        decay_rate -> total decay rate [MeV].
    Output:
        Half-life [yr].
    """
    if not np.isfinite(decay_rate) or decay_rate <= 0.0:
        raise ValueError("decay_rate must be positive and finite.")

    return float(np.log(2.0) * hbar * sectoyr / decay_rate)