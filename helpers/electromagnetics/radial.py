"""Convert potential data and run RADIAL's NUMPOTEN executable."""

import glob
import os
import re
import subprocess as sp
from collections.abc import Iterable
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from helpers.constants import Eh, RAD_dir, a0, fmMeV, me, out_dir, radial_energy_points, tolE


def sample_energy_grid(T: np.ndarray) -> np.ndarray:
    """Create the shared geometric energy grid used for RADIAL calculations."""
    T = np.asarray(T, dtype=float)
    sample_count = min(T.size, radial_energy_points)
    return np.geomspace(T[0], T[-1], sample_count)


def fortran_input(
    custom_potential: Path | None, custom_mesh: Path | None
) -> tuple[Path, Path | None]:
    """Convert potential and optional mesh CSV files to RADIAL input files.

    Parameters
    ----------
    custom_potential : pathlib.Path or None
        Headered CSV file with radius in MeV^-1 and the corresponding ``rV``
        values.
    custom_mesh : pathlib.Path or None
        Optional headered CSV file containing radial mesh values in MeV^-1.

    Returns
    -------
    tuple[pathlib.Path, pathlib.Path or None]
        Paths to the converted potential and optional mesh files.

    Raises
    ------
    ValueError
        If the potential path is absent or does not exist.
    """

    if custom_potential is None:
        raise ValueError("custom_potential must be provided for Fortran input")

    p = Path(custom_potential)
    if not p.exists():
        raise ValueError(f"custom_potential file not found: {p}")

    def L(x):
        """Load a headered numeric CSV file used by the RADIAL interface."""
        return np.loadtxt(x, delimiter=",", skiprows=1)

    r, V = L(p).T
    r *= fmMeV / a0
    pot_path = Path(out_dir) / "pot"
    pot_path.write_text("\n".join(f"{x:.16E} {y:.16E}" for x, y in zip(r, V)))

    msh_path = None

    if custom_mesh is not None and Path(custom_mesh).exists():
        m = L(custom_mesh).ravel() * fmMeV / a0
        msh_path = Path(out_dir) / "msh"
        msh_path.write_text("\n".join(f"{x:.16E}" for x in m))

    return pot_path, msh_path


def write_batch_file(
    T_eh: np.ndarray,
    kappa: int,
    pot: Path,
    msh: Path | None,
    prefix: str,
    wf_dir: Path | None = None,
) -> Path:
    """Write one NUMPOTEN batch file for a set of electron energies.

    Parameters
    ----------
    T_eh : numpy.ndarray
        Electron kinetic energies in Hartree. Zero entries are replaced
        in place by ``tolE`` converted from MeV to Hartree.
    kappa : int
        Relativistic angular-momentum quantum number.
    pot : pathlib.Path
        RADIAL-format potential file.
    msh : pathlib.Path or None
        Optional RADIAL mesh file; ``None`` selects the standard mesh.
    prefix : str
        Output tag, normally ``cm``, ``cp``, ``fm``, or ``fp``.

    Returns
    -------
    pathlib.Path
        Path to the written batch input file.
    """
    out = Path(out_dir)
    wf_dir = (out / "wf" if wf_dir is None else Path(wf_dir)).resolve()
    wf_dir.mkdir(parents=True, exist_ok=True)
    pot_rel = os.path.join("..", "o", Path(pot).name)
    mesh_line = (
        os.path.join("..", "o", Path(msh).name) if (msh and str(msh) != "") else "N"
    )
    lines = [pot_rel, mesh_line]
    T_eh[T_eh == 0] = tolE * 1e6 / Eh
    for i, e in enumerate(T_eh):
        wf_out = os.path.relpath(
            wf_dir / f"{prefix}{i:03d}", start=Path(RAD_dir).resolve()
        )
        lines += ["4", f"{e:.16E} {kappa} 1.0E-15", wf_out]

    lines.append("-1")

    batch = out / f"batch_{prefix}.in"
    batch.write_text("\n".join(lines))

    return batch


def make_job_batches(
    T_eh: np.ndarray, kappa: int, pot_path: Path, msh_path: Path | None
) -> tuple[Path, Path, Path, Path]:
    """Create Coulomb/free NUMPOTEN batches for both signs of kappa.

    Parameters
    ----------
    T_eh : numpy.ndarray
        Electron kinetic energies in Hartree.
    kappa : int
        Relativistic angular-momentum quantum number.
    pot_path : pathlib.Path
        Potential CSV or RADIAL-format potential path used for the Coulomb
        calculation.
    msh_path : pathlib.Path or None
        Optional mesh path passed to each batch writer.

    Returns
    -------
    tuple[pathlib.Path, pathlib.Path, pathlib.Path, pathlib.Path]
        Batch paths in the order ``(cm, cp, fm, fp)``: Coulomb and free runs
        for ``kappa`` and ``-kappa``.
    """

    try:
        data = np.loadtxt(pot_path, delimiter=",", skiprows=1)

        if data.ndim == 1 or data.shape[1] == 1:
            raise ValueError("Expected multiple columns")

    except (ValueError, OSError):
        data = np.loadtxt(pot_path)

    r = data[:, 0]

    fpot_path = Path(out_dir) / "fpot"
    np.savetxt(fpot_path, np.c_[r, np.zeros_like(r)], fmt="%.16E")

    return (
        write_batch_file(T_eh, kappa, pot_path, msh_path, "cm"),
        write_batch_file(T_eh, -kappa, pot_path, msh_path, "cp"),
        write_batch_file(T_eh, kappa, fpot_path, msh_path, "fm"),
        write_batch_file(T_eh, -kappa, fpot_path, msh_path, "fp"),
    )


def run_numpoten(
    batch_files: Iterable[str | os.PathLike[str]] | dict[str, str | os.PathLike[str]],
) -> None:
    """Run NUMPOTEN once for each supplied batch file.

    Parameters
    ----------
    batch_files : iterable of path-like objects or dict
        Batch input paths. An iterable is assigned generated run names; a
        dictionary maps run names to paths.

    Returns
    -------
    None

    Raises
    ------
    RuntimeError
        If NUMPOTEN exits with a nonzero return code.
    OSError
        If the executable or a batch input file cannot be opened.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "wf").mkdir(parents=True, exist_ok=True)

    batch_files = (
        {f"run_{i}": Path(p) for i, p in enumerate(batch_files)}
        if not isinstance(batch_files, dict)
        else {k: Path(v) for k, v in batch_files.items()}
    )

    exe = os.path.join(RAD_dir, "numpoten.exe")

    for k, bf in batch_files.items():
        bf = Path(bf)
        print(f"[RUN] {k}")

        with bf.open() as f:
            result = sp.run(
                [exe],
                stdin=f,
                cwd=RAD_dir,
                capture_output=True,
                text=True,
            )

        if result.returncode != 0:
            raise RuntimeError(
                f"numpoten failed for {k} with exit code "
                f"{result.returncode}\n"
                f"stdout:\n{result.stdout}\n"
                f"stderr:\n{result.stderr}"
            )


def compute_fermi_function(rN: float) -> tuple[np.ndarray, np.ndarray]:
    """Calculate F and E from the generated RADIAL wavefunction files.

    Parameters
    ----------
    rN : float
        Radius in atomic units at which the radial components are evaluated.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray]
        Fermi charge-density factors and current-density factors, ordered by
        the RADIAL energies.

    Raises
    ------
    ValueError
        If a RADIAL energy is at or below the electron rest energy.
    """

    wf_dir = os.path.join(out_dir, "wf")

    def E_of(f):
        """Read the free-state energy, in Hartree, from a RADIAL output file."""
        with open(f) as file:
            for ln in file:
                if "Free state" in ln and "E=" in ln:
                    m = re.search(r"E=\s*([+-]?\d+(?:\.\d+)?[Ee][+-]?\d+)", ln)
                    if m:
                        return float(m.group(1))
        return None

    def PQ(f):
        """Interpolate the large and small radial components at ``rN``."""
        r, P, Q = np.loadtxt(f, usecols=(0, 1, 2), unpack=True)
        return float(CubicSpline(r, P, extrapolate=False)(rN)), float(
            CubicSpline(r, Q, extrapolate=False)(rN)
        )

    def collect(tag):
        """Collect and sort energy and radial-component records by filename tag."""
        out = []
        for f in glob.glob(os.path.join(wf_dir, f"{tag}*")):
            E = E_of(f)
            if E is None:
                continue
            P, Q = PQ(f)
            out.append((E, P, Q))
        return sorted(out)

    cm = collect("cm")
    cp = collect("cp")
    fm = collect("fm")
    fp = collect("fp")

    F, E = [], []

    for i in range(len(cm)):
        density_on = cm[i][1] ** 2 + cp[i][2] ** 2
        current_on = abs(2 * cm[i][1] * cp[i][2])
        density_off = fm[i][1] ** 2 + fp[i][2] ** 2
        F.append(density_on / density_off if density_off != 0 else np.nan)
        electron_energy = me + cm[i][0] * Eh / 1e6
        beta_squared = 1.0 - (me / electron_energy) ** 2
        if beta_squared <= 0.0:
            raise ValueError(
                "RADIAL returned an electron energy at or below its rest energy."
            )
        E.append(
            current_on / (density_off * np.sqrt(beta_squared))
            if density_off != 0
            else np.nan
        )

    return np.array(F), np.array(E)


def read_continuum_wf(path):
    """Read a NUMPOTEN continuum wavefunction in atomic units."""
    r, P, Q = np.loadtxt(
        Path(path),
        comments="#",
        usecols=(0, 1, 2),
        unpack=True,
    )

    return {
        "r_au": r,
        "P": P,
        "Q": Q,
    }
