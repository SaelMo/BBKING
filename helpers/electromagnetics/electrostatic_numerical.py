import os
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline

from helpers.constants import Eh, a0, fmMeV, out_dir

from . import radial


def thomas_fermi(tsteps: int = 100, Nmax: int = 5000) -> tuple[np.ndarray, np.ndarray]:
    """
    Goal:
        Compute the semi-analytical Thomas-Fermi screening function using
        the Majorana expansion method.
    Input:
        tsteps (int) -> number of radial evaluation points
        Nmax (int)   -> number of expansion coefficients
    Output:
        x   (ndarray) -> radial grid (float64)
        phi (ndarray) -> Thomas-Fermi screening function φ(x) (float64)
    Source:
        Majorana solution of the Thomas-Fermi equation (https://arxiv.org/abs/physics/0111167)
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
    b = np.array(
        [float(a[0])] + [float(a[i] - a[i - 1]) for i in range(1, k + 1)], dtype=float
    )
    c = np.array([0.0] + [float(b[i - 1] - b[i]) for i in range(1, k + 1)], dtype=float)

    P = np.poly1d(b[::-1])
    Qp = np.poly1d(c[::-1])

    def Itf(t: float) -> float:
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
    custom_pot: Path,
    rmax: float = 10 * a0 / fmMeV,
    rsteps: int = 1000000,
) -> Path:
    """
    Goal:
        Generate radial potential grid and write CSV output depending on model.
    Input:
        rN (float)->nuclear radius [MeV^-1]
        Z (int)->nuclear charge
        rmax (float)->maximum radius [MeV^-1]
        rsteps (int)->grid points
        model (str)->potential model
    Output:
        path to written potential file
    """

    r = np.linspace(0.0, rmax, rsteps)

    pot_path, header = Path(out_dir) / "rV.csv", "r[MeV^-1],rV[-]"

    if model == "radial_fermi":
        rV = Z * np.ones_like(r)
        np.savetxt(pot_path, np.c_[r, rV], delimiter=",", header=header, comments="")

    elif model == "finite_size_tf_fermi":
        x, phi = thomas_fermi()
        np.savetxt(Path(out_dir) / "tf.csv", np.c_[x, phi], delimiter=",")

        b = float(0.5 * (3 * np.pi / 4) ** (2 / 3) * np.abs(Z) ** (-1 / 3))
        phi_r = CubicSpline(x * b, phi, extrapolate=False)

        rV = -Z * np.where(r < rN, (r / rN) * (3 - (r / rN) ** 2) / 2, 1)
        rV = (rV + 2.0) * phi_r(r) - 2.0

        np.savetxt(pot_path, np.c_[r, rV], delimiter=",", header=header, comments="")

    elif model == "custom_potential":
        pot_path = Path(custom_pot)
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
    custom_potential: Path,
    customcsv_mesh: Path,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Goal:
        Generate electrostatic potential and convert to Fortran-ready mesh/potential files.
    Input:
        T (np.ndarray)->temperature array (MeV)
        rN (float)->nuclear radius (MeV^-1)
        kappa (int)->angular momentum index
        Z (int)->proton number
        model (str)->potential model
        custom_potential (Path)->user supplied potential file
        custom_mesh (Path | None)->optional user supplied mesh file
    Output:
        F, E Tuple[np.ndarray, np.ndarray]
    """
    # if no numerical potential is given, we generate one based on the requested model
    potcsv_path = example_pot(rN, Z, model, custom_potential)

    T, rN = T * 1e6 / Eh, rN * fmMeV / a0

    # turn CSV input into Fortran-readable mesh and potential files
    pot_path, msh_path = radial.fortran_input(potcsv_path, customcsv_mesh)
    radial.make_job_batches(T, kappa, pot_path, msh_path)
    radial.run_numpoten(
        [
            os.path.join(out_dir, f"batch_{suffix}.in")
            for suffix in ["cm", "cp", "fm", "fp"]
        ]
    )
    F, E = radial.compute_fermi_function(rN)

    return F, E
