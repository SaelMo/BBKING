import os
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline

from helpers.constants import Eh, Nmax, a0, fmMeV, out_dir, rsteps, tsteps

from . import radial


def thomas_fermi(tsteps: int = tsteps, Nmax: int = Nmax) -> tuple[np.ndarray, np.ndarray]:
    """
    Compute the semi-analytical Thomas-Fermi screening function using the
    Majorana expansion method.

    Parameters
    ----------
    tsteps : int, optional
        Number of radial evaluation points. Defaults to ``100``.
    Nmax : int, optional
        Maximum number of expansion coefficients. Defaults to ``5000``.

    Returns
    -------
    x : numpy.ndarray
        Dimensionless Thomas-Fermi radial coordinate.
    phi : numpy.ndarray
        Dimensionless Thomas-Fermi screening function evaluated at ``x``.

    References
    ----------
    Majorana solution of the Thomas-Fermi equation:
    https://arxiv.org/abs/physics/0111167
    """

    a: list[float] = [1.0, float(9.0 - np.sqrt(73.0))]

    for m in range(2, int(Nmax)):
        val = (
            sum(
                float(a[m - n])
                * (
                    (n + 1) * float(a[n + 1])
                    - 2 * (n + 4) * float(a[n])
                    + (n + 7) * float(a[n - 1])
                )
                for n in range(1, m - 1)
            )
            + float(a[m - 1]) * (m + 7 - 2 * (m + 3) * float(a[1]))
            + float(a[m - 2]) * (m + 6) * float(a[1])
        ) / float(2 * (m + 8) - (m + 1) * float(a[1]))

        a.append(float(val))
    k: int = int(Nmax - 2)
    b = np.array([float(a[0])] + [float(a[i] - a[i - 1]) for i in range(1, k + 1)], dtype=float)
    c = np.array([0.0] + [float(b[i - 1] - b[i]) for i in range(1, k + 1)], dtype=float)

    P = np.poly1d(b[::-1])
    Qp = np.poly1d(c[::-1])

    def Itf(t: float) -> float:
        """Evaluate the transformed Thomas-Fermi integral at coordinate ``t``."""
        t = float(t)
        val, _ = quad(
            lambda x: float(P(x) / (Qp(x) + 1e-14)),
            float(1.0 - t),
            1.0,
            epsabs=1e-12,
            epsrel=1e-12,
            limit=500,
        )
        return float(val)

    t = np.linspace(0.0, 0.999, int(tsteps))
    Ivals = np.array([float(Itf(float(ti))) for ti in t], dtype=float)

    x = 144.0 ** (1 / 3) * t**2 * np.exp(2 * Ivals)
    phi = np.exp(-6 * Ivals)

    return np.array(x, dtype=float), np.array(phi, dtype=float)


def example_pot(
    rN: float,
    Z: int,
    model: str,
    custom_pot: Path | None,
    rmax: float = 10 * a0 / fmMeV,
    rsteps: int = rsteps,
) -> Path:
    """
    Generate a radial electrostatic potential grid and write it to a CSV file.

    Parameters
    ----------
    rN : float
        Nuclear radius in MeV^-1.
    Z : int
        Nuclear charge.
    model : str
        Potential model to use. Supported models are ``"radial_fermi"``,
        ``"finite_size_tf_fermi"``, and ``"custom_potential"``.
    custom_pot : pathlib.Path or None
        Path to a user-supplied potential file when using the
        ``"custom_potential"`` model; otherwise, pass ``None``.
    rmax : float, optional
        Maximum radius of the grid in MeV^-1. Defaults to
        ``10 * a0 / fmMeV``.
    rsteps : int, optional
        Number of radial grid points. Defaults to ``25 000``.

    Returns
    -------
    pathlib.Path
        Path to the generated or user-supplied potential file.

    Raises
    ------
    ValueError
        If ``custom_pot`` does not exist when using the
        ``"custom_potential"`` model, or if an unsupported potential model is
        specified.
    """

    pot_path, header = Path(out_dir) / "rV.csv", "r[MeV^-1],rV[-]"

    if model == "radial_fermi":
        r = np.linspace(0.0, rmax, rsteps)
        rV = Z * np.ones_like(r)
        np.savetxt(pot_path, np.c_[r, rV], delimiter=",", header=header, comments="")
    elif model == "finite_size_tf_fermi":
        nuclear_mesh_fraction = 0.75
        r_transition = 0.10  # MeV^-1

        n_inner = int(round(nuclear_mesh_fraction * rsteps))
        n_outer = rsteps - n_inner

        r_inner = np.linspace(0.0, r_transition, n_inner)
        r_outer = np.geomspace(r_transition, rmax, n_outer + 1)[1:]

        r = np.concatenate((r_inner, r_outer))

        x, phi = thomas_fermi()
        np.savetxt(Path(out_dir) / "tf.csv", np.c_[x, phi], delimiter=",")

        b = float(0.5 * (3 * np.pi / 4) ** (2 / 3) * np.abs(Z) ** (-1 / 3)) * (a0 / fmMeV)
        phi_r = CubicSpline(x * b, phi, extrapolate=False)

        rV = Z * np.where(r < rN, (r / rN) * (3 - (r / rN) ** 2) / 2, 1)
        rV = (rV + 2.0) * phi_r(r) - 2.0

        np.savetxt(pot_path, np.c_[r, rV], delimiter=",", header=header, comments="")
    elif model == "custom_potential":
        if custom_pot is None:
            raise ValueError("custom_pot must be provided when model='custom_potential'.")
        pot_path = custom_pot

        if not pot_path.exists():
            raise ValueError(f"custom_pot not found: {pot_path}")
    else:
        raise ValueError(f"invalid model: {model}")
    return pot_path


def num_pot(
    T: np.ndarray,
    rN: float,
    kappa: int,
    Z: int,
    model: str,
    custom_potential: Path | None,
    customcsv_mesh: Path | None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Generate an electrostatic potential and prepare the mesh and potential
    files required by RADIAL's NUMPOTEN program.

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
    model : str
        Potential model to use.
    custom_potential : pathlib.Path or None
        Path to a user-supplied electrostatic potential file for the
        ``"custom_potential"`` model; otherwise, pass ``None``.
    customcsv_mesh : pathlib.Path or None
        Optional path to a user-supplied radial mesh file.

    Returns
    -------
    F : numpy.ndarray
        Numerical Fermi-function values.
    E : numpy.ndarray
        Numerical electron-factor values.
    """
    # reduce energy density to speed up code, interpolate later

    T = np.asarray(T, dtype=float)
    positive_T = T[T > 0.0]

    density = 80

    if np.any(T == 0.0):
        coarse_energy = np.concatenate(
            (
                [0.0],
                np.geomspace(positive_T[0], T[-1], density-1),
            )
        )
    else:
        coarse_energy = np.geomspace(positive_T[0], T[-1], density)
    # if no numerical potential is given, we generate one based on the requested model

    potcsv_path = example_pot(rN, Z, model, custom_potential)

    T_au, rN = coarse_energy * 1e6 / Eh, rN * fmMeV / a0

    # turn CSV input into Fortran-readable mesh and potential files

    pot_path, msh_path = radial.fortran_input(potcsv_path, customcsv_mesh)
    radial.make_job_batches(T_au, kappa, pot_path, msh_path)
    radial.run_numpoten(
        [os.path.join(out_dir, f"batch_{suffix}.in") for suffix in ["cm", "cp", "fm", "fp"]]
    )
    F_coarse, E_coarse = radial.compute_fermi_function(rN)

    F = CubicSpline(coarse_energy, F_coarse, extrapolate=True)(T)
    E = CubicSpline(coarse_energy, E_coarse, extrapolate=True)(T)

    return F, E
