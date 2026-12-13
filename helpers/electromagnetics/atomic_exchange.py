from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline

from helpers.constants import Eh, a0, fmMeV, out_dir, tolE

from . import dhfs, electrostatic_numerical, radial

_GL_X, _GL_W = np.polynomial.legendre.leggauss(8)


def _strictly_increasing(r, *arrays):
    r, idx = np.unique(np.asarray(r, dtype=float), return_index=True)
    return (r, *[np.asarray(a)[idx] for a in arrays])


def overlap_cubic_gauss(r_a, P_a, Q_a, r_b, P_b, Q_b):
    """Integral of P_a*P_b + Q_a*Q_b over the common radial range."""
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


def exchange_interpolator(cnf, T_grid=None, points=80):
    """Return factor(T) = 1 + eta(T), spline in log T on T_grid (MeV)."""
    if T_grid is None:
        T_grid = np.geomspace(tolE, cnf["Q"], points)
    T_grid = np.asarray(T_grid, dtype=float)
    eta = atomic_exchange(cnf, T_grid)
    spline = CubicSpline(np.log(T_grid), eta, extrapolate=False)
    lower, upper = T_grid[0], T_grid[-1]

    def factor(T):
        T = np.asarray(T, dtype=float)
        if np.any(T < lower * (1 - 1e-12)) or np.any(T > upper * (1 + 1e-12)):
            raise ValueError("Exchange factor requested outside its tabulated range.")
        return 1.0 + spline(np.log(np.clip(T, lower, upper)))

    return factor


def bound_wfs(cnf, label):
    if label == "initial":
        DHFS_in = dhfs.parent_input(cnf)
    elif label == "final":
        DHFS_in = dhfs.daughter_input(cnf)
    else:
        raise ValueError

    DHFS_dir = dhfs.run_dhfs(cnf, DHFS_in)
    orbitals = dhfs.read_wf(DHFS_dir)
    return orbitals


def cont_wfs(cnf, T):
    """Generate daughter continuum states, keyed by (T_MeV, kappa)."""
    T = np.atleast_1d(np.asarray(T, dtype=float))

    if (
        T.ndim != 1
        or T.size == 0
        or not np.all(np.isfinite(T))
        or np.any(T <= 0.0)
        or np.any(np.diff(T) <= 0.0)
    ):
        raise ValueError(
            "T must contain strictly increasing positive kinetic energies."
        )

    potential_path, custom_mesh = electrostatic_numerical.dhfs_pot(cnf)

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
        radial.write_batch_file(T_au, -1, pot_path, msh_path, "cm", wf_dir=wf_dir),
        radial.write_batch_file(T_au, +1, pot_path, msh_path, "cp", wf_dir=wf_dir),
    ]
    radial.run_numpoten(batches)

    return {
        (float(energy), kappa): radial.read_continuum_wf(wf_dir / f"{prefix}{i:03d}")
        for kappa, prefix in ((-1, "cm"), (+1, "cp"))
        for i, energy in enumerate(T)
    }


def integral_bb(cnf):
    initial = bound_wfs(cnf, "initial")
    final = bound_wfs(cnf, "final")

    overlaps = {}

    for key, b_i in initial.items():
        b_f = final[key]
        overlaps[key] = overlap_cubic_gauss(
            b_f["r_au"],
            b_f["P"],
            b_f["Q"],
            b_i["r_au"],
            b_i["P"],
            b_i["Q"],
        )

    return overlaps, final


def integral_cb(cnf, T):
    initial = bound_wfs(cnf, "initial")
    final = cont_wfs(cnf, T)

    overlaps = {}

    for (energy, kappa), c_f in final.items():
        for (n, kappa_i), b_i in initial.items():
            if kappa_i != kappa:
                continue

            overlaps[(energy, n, kappa)] = overlap_cubic_gauss(
                c_f["r_au"],
                c_f["P"],
                c_f["Q"],
                b_i["r_au"],
                b_i["P"],
                b_i["Q"],
            )

    return overlaps, final


def wf_at_radius(wf, rN, component="P"):
    """Interpolate a radial component without extrapolation."""
    r = wf["r_au"]
    r_au = rN * fmMeV / a0
    if not r[0] <= r_au <= r[-1]:
        raise ValueError("Requested radius is outside the wavefunction grid.")

    return np.interp(r_au, r, wf[component])


def exchange_amplitude(cnf, T):
    T = np.atleast_1d(np.asarray(T, dtype=float))

    I_bb, final_b = integral_bb(cnf)
    I_cb, final_c = integral_cb(cnf, T)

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

                amplitude[i] -= prefactor * I_cb[(energy, n, kappa)] / I_bb[(n, kappa)]

        amplitudes[channel] = amplitude

    return amplitudes, final_c


def atomic_exchange(cnf, T):
    """Compute the single-electron atomic exchange correction."""
    T = np.atleast_1d(np.asarray(T, dtype=float))

    amplitudes, final_c = exchange_amplitude(cnf, T)
    T_s = amplitudes["s"]
    T_p = amplitudes["p"]

    rN = cnf["rN"]

    P_s_R = np.array([wf_at_radius(final_c[(energy, -1)], rN, "P") for energy in T])
    Q_p_R = np.array([wf_at_radius(final_c[(energy, +1)], rN, "Q") for energy in T])

    density_s = np.abs(P_s_R) ** 2
    density_p = np.abs(Q_p_R) ** 2
    density = density_s + density_p

    if np.any(density == 0.0):
        raise ZeroDivisionError("Continuum surface density is zero.")

    f_s = density_s / density

    eta = f_s * (2.0 * np.real(T_s) + np.abs(T_s) ** 2) + (1.0 - f_s) * (
        2.0 * np.real(T_p) + np.abs(T_p) ** 2
    )

    return eta


if __name__ == "__main__":
    # testing purposes
    cnf = {
        "project_name": "Mo100_exchange_test",
        "output_folder": "C:\\Users\\ianth\\Thesis\\BBKING\\BBKING_output",
        "output_mode": ["T1/2", "dGamma/dTee"],
        "interaction": "2nbb",
        "nuclear_model": "QRPA_simko_2018",
        "proton_number": 42,
        "nucleon_number": 100,
        "rN": 0.028226786773124585,
        "nuclear_order": 0,
        "electrostatic_model": "DHFS",
        "kappa": -1,
        "energy_bin_width": 0.001,
        "full_pr": False,
        "radiative_correction": False,
        "renormalisation_scale": False,
        "pion_exchange": False,
        "weak_magnetism": False,
        "double_fermi": False,
        "hard_radcorr": False,
        "debug": False,
        "json_filename": "Mo_100_test.json",
        "custom_input": {},
        "mu": False,
        "gA": 1.269,
        "MGT1": 0.112,
        "Q": 3.0344,
        "xi31": 0,
        "xi51": 0,
        "kappa_wm": 0.0,
        "delta0": 1.0,
        "delta2": 1.0,
        "Zd": -44,
    }

    T = np.geomspace(tolE, cnf["Q"], 80)

    exchange = atomic_exchange(cnf, T)

    plt.plot(T, exchange)
    plt.show()
