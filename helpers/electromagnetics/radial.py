"""File conversion and subprocess orchestration for the RADIAL solver."""

import glob
import os
import re
import subprocess as sp
from collections.abc import Iterable
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from helpers.constants import Eh, RAD_dir, a0, fmMeV, me, out_dir, tolE


def fortran_input(
    custom_potential: Path | None, custom_mesh: Path | None
) -> tuple[Path, Path | None]:
    """
    Convert a CSV potential and optional mesh into RADIAL input files.

    Parameters
    ----------
    custom_potential : pathlib.Path or None
        Path to a CSV file containing the radial coordinate and potential.
        The radial coordinate is expected in MeV^-1.
    custom_mesh : pathlib.Path or None
        Optional path to a CSV file containing a radial mesh. The radial
        coordinate is expected in MeV^-1.

    Returns
    -------
    pot_path : pathlib.Path
        Path to the generated RADIAL potential file.
    msh_path : pathlib.Path or None
        Path to the generated RADIAL mesh file, or ``None`` if no custom mesh
        was provided.

    Raises
    ------
    ValueError
        If ``custom_potential`` is ``None`` or does not exist.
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
    T_eh: np.ndarray, kappa: int, pot: Path, msh: Path | None, prefix: str
) -> Path:
    """
    Create a RADIAL NUMPOTEN batch input file.

    Parameters
    ----------
    T_eh : numpy.ndarray
        Electron kinetic energies in Hartree.
    kappa : int
        Relativistic angular-momentum quantum number.
    pot : pathlib.Path
        Path to the electrostatic potential file.
    msh : pathlib.Path or None
        Path to the radial mesh file. The current batch-file format uses the
        standard relative mesh path.
    prefix : str
        Prefix identifying the calculation type. Expected values include
        ``"cm"``, ``"cp"``, ``"fm"``, and ``"fp"``.

    Returns
    -------
    pathlib.Path
        Path to the generated batch input file.

    Notes
    -----
    Zero-valued energies in ``T_eh`` are replaced by ``tolE`` before the
    batch file is written.
    """
    out = Path(out_dir)
    pot_rel = os.path.join("..", "o", Path(pot).name)
    mesh_line = os.path.join("..", "o", Path(msh).name) if (msh and str(msh) != "") else "N"
    lines = [pot_rel, mesh_line]
    T_eh[T_eh == 0] = tolE
    for i, e in enumerate(T_eh):
        wf_out = os.path.join("..", "o", "wf", f"{prefix}{i:03d}")
        lines += ["4", f"{e:.16E} {kappa} 1.0E-15", wf_out]

    lines.append("-1")

    batch = out / f"batch_{prefix}.in"
    batch.write_text("\n".join(lines))

    return batch


def make_job_batches(
    T_eh: np.ndarray, kappa: int, pot_path: Path, msh_path: Path | None
) -> tuple[Path, Path, Path, Path]:
    """
    Create NUMPOTEN batch input files for Coulomb and free-potential runs.

    Parameters
    ----------
    T_eh : numpy.ndarray
        Electron kinetic energies in Hartree.
    kappa : int
        Relativistic angular-momentum quantum number.
    pot_path : pathlib.Path
        Path to the electrostatic potential file.
    msh_path : pathlib.Path or None
        Path to the radial mesh file. This parameter is retained for
        consistency with the numerical-potential pipeline.

    Returns
    -------
    cm : pathlib.Path
        Batch file for the Coulomb potential with the specified ``kappa``.
    cp : pathlib.Path
        Batch file for the Coulomb potential with ``-kappa``.
    fm : pathlib.Path
        Batch file for the free potential with the specified ``kappa``.
    fp : pathlib.Path
        Batch file for the free potential with ``-kappa``.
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
    batch_files: Iterable[str | os.PathLike[str]]
    | dict[str, str | os.PathLike[str]],
) -> None:
    """
    Run RADIAL's NUMPOTEN executable for a collection of batch files.

    Parameters
    ----------
    batch_files : iterable of path-like objects or dictionary of names to paths
        Batch input files to execute. Strings and ``pathlib.Path`` objects
        are accepted. If an iterable is provided, the files are assigned
        automatically generated names; a dictionary can associate calculation
        names with batch-file paths.

    Raises
    ------
    RuntimeError
        If NUMPOTEN exits with a non-zero return code.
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
    """
    Compute numerical Fermi functions from RADIAL wavefunction outputs.

    Parameters
    ----------
    rN : float
        Nuclear radius in atomic units. The radial wavefunction components
        are interpolated and evaluated at this radius.

    Returns
    -------
    tuple[numpy.ndarray, numpy.ndarray]
        ``(F, E)`` arrays: numerical Fermi-function values calculated from
        the Coulomb and free wavefunction densities, followed by numerical
        electron-factor values calculated from the Coulomb wavefunction
        components and free-wavefunction density.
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
            raise ValueError("RADIAL returned an electron energy at or below its rest energy.")
        E.append(
            current_on / (density_off * np.sqrt(beta_squared))
            if density_off != 0
            else np.nan
        )

    return np.array(F), np.array(E)
