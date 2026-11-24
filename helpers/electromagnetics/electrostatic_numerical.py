"""Generate electrostatic potentials and obtain numerical electron factors."""

import os
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline

from helpers.constants import Eh, Nmax, a0, fmMeV, out_dir, rsteps, tsteps

from . import dhfs, radial


def thomas_fermi(tsteps: int = tsteps, Nmax: int = Nmax) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the Thomas-Fermi screening function by the Majorana expansion.

    Parameters
    ----------
    tsteps : int, default=100
        Number of transformed-coordinate samples.
    Nmax : int, default=80
        Number-of-terms setting used to construct the Majorana expansion.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray]
        Dimensionless Thomas-Fermi coordinate ``x`` and screening function
        ``phi(x)``.

    References
    ----------
    O. E. Rössler, *Majorana solution of the Thomas-Fermi equation*,
    https://arxiv.org/abs/physics/0111167.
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
    """Create a radial potential file for the selected electrostatic model.

    Parameters
    ----------
    rN : float
        Nuclear radius in MeV^-1.
    Z : int
        Signed charge number used to construct the potential.
    model : str
        One of ``radial_fermi``, ``finite_size_tf_fermi``, or
        ``custom_potential``.
    custom_pot : pathlib.Path or None
        Existing CSV potential path required for ``custom_potential``.
    rmax : float, default=10 * a0 / fmMeV
        Maximum generated radius in MeV^-1.
    rsteps : int, default=25000
        Number of radial samples for generated potential grids.

    Returns
    -------
    pathlib.Path
        Generated potential path, or the supplied path for
        ``custom_potential``.

    Raises
    ------
    ValueError
        If the model is unsupported or the required custom potential is
        absent or does not exist.

    Notes
    -----
    Generated CSV files contain radius and ``rV`` columns. The finite-size
    Thomas-Fermi option uses a dense inner radial mesh and a geometric outer
    mesh.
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
    elif model == "DHFS":
        if custom_pot is None or not Path(custom_pot).is_file():
            raise ValueError("A DHFS .tab file is required for model='dhfs'.")

        # DHFS .tab columns:
        # 0: radius (a0)
        # 1: r * V_ext = r * (V_nuc + V_el)
        # 2: r * V_nuc
        # 3: r * V_el
        # 4: r * V_ex (Latter-corrected)
        # 5: electron density rho (a0^-3)
        r_au, rV_ext, rho = np.loadtxt(
            custom_pot, comments="#", usecols=(0, 1, 5), unpack=True
        )

        # Reconstruct the uncorrected Slater exchange contribution.
        # x_alpha is the DHFS input parameter C5 (1.5 for Slater exchange).
        x_alpha = 1.5
        rV_ex = (
            -x_alpha
            * (3.0 / np.pi) ** (1.0 / 3.0)
            * r_au
            * np.cbrt(np.maximum(rho, 0.0))
        )

        # Modified DHFS potential: nuclear + direct electronic + Slater exchange.
        rV = rV_ext + rV_ex

        r_mev_inv = r_au * a0 / fmMeV
        pot_path = Path(out_dir) / f"{Path(custom_pot).stem}_rV.csv"

        np.savetxt(
            pot_path,
            np.c_[r_mev_inv, rV],
            delimiter=",",
            header=header,
            comments="",
        )
    elif model == "custom_potential":
        if custom_pot is None:
            raise ValueError("custom_pot must be provided when model='custom_potential'.")
        pot_path = custom_pot

        if not pot_path.exists():
            raise ValueError(f"custom_pot not found: {pot_path}")
    else:
        raise ValueError(f"invalid model: {model}")
    return pot_path

def dhfs_pot(cnf):
    input = dhfs.daughter_input(cnf)
    run_dir = dhfs.run_dhfs(cnf, input, "daughter")

    Z_daughter = abs(int(cnf["Zd"]))
    potential_path = run_dir / f"dhfs{Z_daughter:03d}.tab"

    if not potential_path.is_file():
        raise FileNotFoundError(f"DHFS potential not found: {potential_path}")

    return potential_path, None


def num_pot(
    T: np.ndarray,
    rN: float,
    kappa: int,
    Z: int,
    model: str,
    custom_potential: Path | None,
    customcsv_mesh: Path | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Run RADIAL NUMPOTEN and interpolate the resulting electron factors.

    Parameters
    ----------
    T : numpy.ndarray
        Electron kinetic energies in MeV at which factors are required.
    rN : float
        Nuclear radius in MeV^-1.
    kappa : int
        Relativistic angular-momentum quantum number.
    Z : int
        Signed Coulomb charge number.
    model : str
        Potential model passed to :func:`example_pot`.
    custom_potential : pathlib.Path or None
        Potential CSV path for the custom-potential model.
    customcsv_mesh : pathlib.Path or None
        Optional custom radial mesh CSV path.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray]
        Interpolated dimensionless factors ``(F, E)`` on the requested
        energies.

    Notes
    -----
    RADIAL is run on an internal grid of up to 80 energies, and cubic splines
    with extrapolation enabled are used to evaluate the requested grid.
    Energy and radius inputs are converted to the atomic units expected by
    RADIAL.
    """
    # reduce energy density to speed up code, interpolate later

    T = np.asarray(T, dtype=float)
    positive_T = T[T > 0.0]

    density = 80

    if np.any(T == 0.0):
        coarse_energy = np.concatenate(
            (
                [0.0],
                np.geomspace(positive_T[0], T[-1], density - 1),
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
