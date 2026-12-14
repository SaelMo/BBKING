from pathlib import Path
from typing import Any

import numpy as np
from scipy.interpolate import CubicSpline

from helpers.constants import Eh, a0, fmMeV, out_dir

from . import dhfs, electrostatic_numerical, radial


def _strictly_increasing(
    r: np.ndarray | list[float],
    *arrays: np.ndarray | list[float],
) -> tuple[np.ndarray, ...]:
    """Remove duplicate radii and return radius-aligned unique arrays."""
    r, idx = np.unique(np.asarray(r, dtype=float), return_index=True)
    return (r, *[np.asarray(a)[idx] for a in arrays])


def overlap_cubic_gauss(
    r_a: np.ndarray | list[float],
    P_a: np.ndarray | list[float],
    Q_a: np.ndarray | list[float],
    r_b: np.ndarray | list[float],
    P_b: np.ndarray | list[float],
    Q_b: np.ndarray | list[float],
) -> float:
    """Integrate ``P_a*P_b + Q_a*Q_b`` over the common radial range.

    Parameters
    ----------
    r_a, r_b : array-like
        Radial grids for the two wavefunctions.
    P_a, Q_a : array-like
        Large and small components on ``r_a``.
    P_b, Q_b : array-like
        Large and small components on ``r_b``.

    Returns
    -------
    float
        Cubic-spline overlap evaluated with eight-point Gauss-Legendre quadrature.
    """
    _GL_X, _GL_W = np.polynomial.legendre.leggauss(8)
    
    r_a, P_a, Q_a = _strictly_increasing(r_a, P_a, Q_a)
    r_b, P_b, Q_b = _strictly_increasing(r_b, P_b, Q_b)

    r_min = max(r_a[0], r_b[0])
    r_max = min(r_a[-1], r_b[-1])
    r = np.union1d(r_a, r_b)
    r = r[(r >= r_min) & (r <= r_max)]
    if r.size < 2:
        raise ValueError("No usable common radial range.")

    sP_a, sQ_a = CubicSpline(r_a, P_a), CubicSpline(r_a, Q_a)
    sP_b, sQ_b = CubicSpline(r_b, P_b), CubicSpline(r_b, Q_b)

    half = 0.5 * np.diff(r)
    x = 0.5 * (r[:-1] + r[1:])[:, None] + half[:, None] * _GL_X
    w = half[:, None] * _GL_W
    return np.sum(w * (sP_a(x) * sP_b(x) + sQ_a(x) * sQ_b(x)))


def exchange_interpolator(
    cnf: dict[str, Any],
    T_grid: np.ndarray | list[float]
) -> Any:
    """Build the exchange factor ``factor(T) = 1 + eta(T)``.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration.
    T_grid : array-like or None, optional
        Strictly increasing kinetic energies in MeV at which to tabulate the exchange factor.
    Returns
    -------
    callable
        Cubic-spline factor function of kinetic energy in MeV.
    """
    T_grid = np.asarray(T_grid, dtype=float)
    T_radial = radial.sample_energy_grid(T_grid)
    eta = atomic_exchange(cnf, T_radial)
    spline = CubicSpline(np.log(T_radial), eta, extrapolate=False)
    lower, upper = T_grid[0], T_grid[-1]

    def factor(T: float | np.ndarray) -> float | np.ndarray:
        """Evaluate the tabulated exchange factor with range checking."""
        T = np.asarray(T, dtype=float)
        if np.any(T < lower * (1 - 1e-12)) or np.any(T > upper * (1 + 1e-12)):
            raise ValueError("Exchange factor requested outside its tabulated range.")
        return 1.0 + spline(np.log(np.clip(T, lower, upper)))

    return factor


def bound_wfs(
    cnf: dict[str, Any], label: str
) -> dict[tuple[int, int], dict[str, np.ndarray]]:
    """Generate or read DHFS bound orbitals for one decay state.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration.
    label : {"initial", "final"}
        Decay state whose orbitals are requested.

    Returns
    -------
    dict
        Bound orbitals keyed by ``(n, kappa)``.

    Raises
    ------
    ValueError
        If ``label`` is not ``"initial"`` or ``"final"``.
    """
    orbitals, _ = _bound_wfs(cnf, label)
    return orbitals


def _bound_wfs(
    cnf: dict[str, Any], label: str
) -> tuple[dict[tuple[int, int], dict[str, np.ndarray]], Path]:
    """Generate or read bound orbitals and return their DHFS run directory."""
    if label == "initial":
        run_label = "parent"
    elif label == "final":
        run_label = "daughter"
    else:
        raise ValueError

    existing_dir = (
        Path(out_dir) / f"temp_dhfs_{cnf['project_name']}" / run_label
    )
    if all(
        (existing_dir / filename).is_file()
        for filename in ("rwavefcts.dat", "bound_potential.dat")
    ):
        return dhfs.read_wf(existing_dir), existing_dir

    if label == "initial":
        DHFS_in = dhfs.parent_input(cnf)
    else:
        DHFS_in = dhfs.daughter_input(cnf)

    DHFS_dir = dhfs.run_dhfs(cnf, DHFS_in)
    orbitals = dhfs.read_wf(DHFS_dir)
    return orbitals, DHFS_dir


def cont_wfs(
    cnf: dict[str, Any],
    T: float | np.ndarray | list[float],
    potential_path: Path | None = None,
) -> dict[tuple[float, int], dict[str, np.ndarray]]:
    """Generate daughter continuum states keyed by ``(T_MeV, kappa)``.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration.
    T : float or array-like
        Positive strictly increasing kinetic energies in MeV.
    potential_path : pathlib.Path or None, optional
        Existing daughter DHFS potential. If omitted, it is generated as before.

    Returns
    -------
    dict
        Continuum wavefunctions for s1/2 and p1/2 channels.
    """
    T = np.atleast_1d(np.asarray(T, dtype=float))

    if (
        T.ndim != 1
        or T.size == 0
        or not np.all(np.isfinite(T))
        or np.any(T <= 0.0)
        or np.any(np.diff(T) <= 0.0)
    ):
        raise ValueError("T must contain strictly increasing positive kinetic energies.")

    if potential_path is None:
        potential_path, custom_mesh = electrostatic_numerical.dhfs_pot(cnf)
    else:
        custom_mesh = None

    potcsv_path = electrostatic_numerical.example_pot(
        cnf["rN"],
        cnf["Zd"],
        "DHFS",
        potential_path,
    )

    T_au = T * 1e6 / Eh
    pot_path, msh_path = radial.fortran_input(potcsv_path, custom_mesh)

    # Remove previous continuum outputs before regenerating them.
    wf_dir = Path(out_dir) / "ex"
    wf_dir.mkdir(parents=True, exist_ok=True)

    for prefix in ("cm", "cp"):
        for path in wf_dir.glob(f"{prefix}[0-9]*"):
            if path.is_file():
                path.unlink()

    # With kappa=-1, cm contains s1/2 and cp contains p1/2 states.
    batches = [
        radial.write_batch_file(
            T_au, -1, pot_path, msh_path, "cm", wf_dir=wf_dir
        ),
        radial.write_batch_file(
            T_au, +1, pot_path, msh_path, "cp", wf_dir=wf_dir
        ),
    ]
    radial.run_numpoten(batches)

    return {
        (float(energy), kappa): radial.read_continuum_wf(
            wf_dir / f"{prefix}{i:03d}"
        )
        for kappa, prefix in ((-1, "cm"), (+1, "cp"))
        for i, energy in enumerate(T)
    }
    

def integral_bb(
    cnf: dict[str, Any],
    initial: dict[tuple[int, int], dict[str, np.ndarray]] | None = None,
    final: dict[tuple[int, int], dict[str, np.ndarray]] | None = None,
) -> tuple[
    dict[tuple[int, int], float],
    dict[tuple[int, int], dict[str, np.ndarray]],
]:
    """Calculate bound-bound overlaps and final bound orbitals.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration.
    initial, final : dict or None, optional
        Precomputed initial- and final-state bound orbitals.

    Returns
    -------
    tuple[dict, dict]
        Initial-to-final bound overlaps and final-state orbitals.
    """
    if initial is None:
        initial = bound_wfs(cnf, "initial")
    if final is None:
        final = bound_wfs(cnf, "final")

    overlaps = {}

    for key, b_i in initial.items():
        b_f = final[key]
        overlaps[key] = overlap_cubic_gauss(
            b_f["r_au"], b_f["P"], b_f["Q"],
            b_i["r_au"], b_i["P"], b_i["Q"],
        )

    return overlaps, final


def integral_cb(
    cnf: dict[str, Any],
    T: float | np.ndarray | list[float],
    initial: dict[tuple[int, int], dict[str, np.ndarray]] | None = None,
    potential_path: Path | None = None,
) -> tuple[
    dict[tuple[float, int, int], float],
    dict[tuple[float, int], dict[str, np.ndarray]],
]:
    """Calculate continuum-bound overlaps on a kinetic-energy grid.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration.
    T : float or array-like
        Kinetic energies in MeV.
    initial : dict or None, optional
        Precomputed initial-state bound orbitals.
    potential_path : pathlib.Path or None, optional
        Existing daughter DHFS potential for generating continuum orbitals.

    Returns
    -------
    tuple[dict, dict]
        Continuum-bound overlaps and final continuum orbitals.
    """
    if initial is None:
        initial = bound_wfs(cnf, "initial")
    final = cont_wfs(cnf, T, potential_path)

    overlaps = {}

    for (energy, kappa), c_f in final.items():
        for (n, kappa_i), b_i in initial.items():
            if kappa_i != kappa:
                continue

            overlaps[(energy, n, kappa)] = overlap_cubic_gauss(
                c_f["r_au"], c_f["P"], c_f["Q"],
                b_i["r_au"], b_i["P"], b_i["Q"],
            )

    return overlaps, final


def wf_at_radius(
    wf: dict[str, np.ndarray],
    rN: float,
    component: str = "P",
) -> float:
    """Interpolate a radial component at the nuclear radius.

    Parameters
    ----------
    wf : dict[str, numpy.ndarray]
        Wavefunction containing ``r_au``, ``P``, and ``Q`` arrays.
    rN : float
        Nuclear radius in fm.
    component : {"P", "Q"}, default="P"
        Radial component to evaluate.

    Returns
    -------
    float
        Interpolated component value.

    Raises
    ------
    ValueError
        If the radius lies outside the wavefunction grid.
    """
    r = wf["r_au"]
    r_au = rN * fmMeV / a0
    if not r[0] <= r_au <= r[-1]:
        raise ValueError("Requested radius is outside the wavefunction grid.")

    return float(np.interp(r_au, r, wf[component]))

def exchange_amplitude(
    cnf: dict[str, Any],
    T: float | np.ndarray | list[float],
) -> tuple[
    dict[str, np.ndarray],
    dict[tuple[float, int], dict[str, np.ndarray]],
]:
    """Calculate s1/2 and p1/2 atomic-exchange amplitudes.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration.
    T : float or array-like
        Electron kinetic energies in MeV.
    Returns
    -------
    tuple[dict, dict]
        Channel amplitudes and final continuum orbitals.
    """
    T = np.atleast_1d(np.asarray(T, dtype=float))

    initial, _ = _bound_wfs(cnf, "initial")
    final_b, final_dir = _bound_wfs(cnf, "final")
    daughter_potential = final_dir / "bound_potential.dat"

    I_bb, final_b = integral_bb(cnf, initial, final_b)
    I_cb, final_c = integral_cb(cnf, T, initial, daughter_potential)

    rN = cnf["rN"]
    amplitudes = {}

    for channel, kappa, component in (
        ("s", -1, "P"),
        ("p", +1, "Q"),
    ):
        bound_surface = {
            n: wf_at_radius(b_f, rN, component)
            for (n, kappa_b), b_f in final_b.items()
            if kappa_b == kappa
        }

        amplitude = np.zeros(T.size, dtype=complex)

        for i, energy in enumerate(T):
            c_f = final_c[(energy, kappa)]
            c_R = wf_at_radius(c_f, rN, component)

            if c_R == 0:
                raise ZeroDivisionError(
                    f"Continuum {component} component is zero "
                    f"at T={energy} MeV, kappa={kappa}."
                )

            for n, b_R in bound_surface.items():
                prefactor = np.conjugate(b_R) / np.conjugate(c_R)

                amplitude[i] -= (
                    prefactor
                    * I_cb[(energy, n, kappa)]
                    / I_bb[(n, kappa)]
                )

        amplitudes[channel] = amplitude

    return amplitudes, final_c


def atomic_exchange(
    cnf: dict[str, Any],
    T: float | np.ndarray | list[float],
) -> np.ndarray:
    """Compute the single-electron atomic exchange correction.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration.
    T : float or array-like
        Electron kinetic energies in MeV.
    Returns
    -------
    numpy.ndarray
        Exchange correction ``eta(T)``.

    Raises
    ------
    ZeroDivisionError
        If the continuum surface density is zero.
    """
    T = np.atleast_1d(np.asarray(T, dtype=float))

    amplitudes, final_c = exchange_amplitude(cnf, T)
    T_s = amplitudes["s"]
    T_p = amplitudes["p"]

    rN = cnf["rN"]

    P_s_R = np.array([
        wf_at_radius(final_c[(energy, -1)], rN, "P")
        for energy in T
    ])
    Q_p_R = np.array([
        wf_at_radius(final_c[(energy, +1)], rN, "Q")
        for energy in T
    ])

    density_s = np.abs(P_s_R)**2
    density_p = np.abs(Q_p_R)**2
    density = density_s + density_p

    if np.any(density == 0.0):
        raise ZeroDivisionError("Continuum surface density is zero.")

    f_s = density_s / density

    eta = (
        f_s * (2.0 * np.real(T_s) + np.abs(T_s)**2)
        + (1.0 - f_s) * (2.0 * np.real(T_p) + np.abs(T_p)**2)
    )

    return eta
