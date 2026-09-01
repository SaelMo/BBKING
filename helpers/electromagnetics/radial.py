import glob
import os
import re
import subprocess as sp
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from helpers.constants import RAD_dir, a0, fmMeV, out_dir, tolE


def fortran_input(
    custom_potential: Path | None, custom_mesh: Path | None
) -> tuple[Path, Path | None]:
    """
    Goal:
        Convert (r, V) into Fortran-readable msh and pot files.
    Input:
        custom_potential (Path|None)->CSV (r, V) in MeV^-1
        custom_mesh (Path|None)->optional CSV mesh in MeV^-1
    Output:
        msh and pot file paths
    """

    if custom_potential is None:
        raise ValueError("custom_potential must be provided for Fortran input")

    p = Path(custom_potential)
    if not p.exists():
        raise ValueError(f"custom_potential file not found: {p}")

    def L(x):
        return np.loadtxt(x, delimiter=",", skiprows=1)

    r, V = L(p).T
    r *= fmMeV / a0
    pot_path = p.with_name("pot")
    pot_path.write_text("\n".join(f"{x:.16E} {y:.16E}" for x, y in zip(r, V)))

    msh_path = None

    if custom_mesh is not None and Path(custom_mesh).exists():
        m = L(custom_mesh).ravel() * a0 / fmMeV
        msh_path = p.with_name("msh")
        msh_path.write_text("\n".join(f"{x:.16E}" for x in m))

    return pot_path, msh_path


def write_batch_file(
    T_eh: np.ndarray, kappa: int, pot: Path, msh: Path | None, prefix: str
) -> Path:
    """
    Goal:
        Build numpoten batch file with correct relative paths.
    Input:
        T_eh (NDArray)->energies [Hartree]
        kappa (int)->angular channel
        pot (Path)->o/pot or o/fpot
        msh (Path|None)->o/msh or empty
        prefix (str)->cm, cp, fm, fp
    Output:
        Path->batch file path
    """
    out = Path(out_dir)
    pot_rel = os.path.join("..", "o", Path(pot).name)
    # mesh_line = os.path.join("..", "o", Path(msh).name) if (msh and str(msh) != "") else "N"
    mesh_line = "../o/msh"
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
    Goal:
        Build numpoten batch input files for scattering runs.
    Input:
        T_eh (array-like)->electron energies [Hartree]
        kappa (int)->angular momentum channel
        pot_path (Path)->potential file (r,V)
        msh_path (Path|None)->mesh file (unused but kept for pipeline consistency)
    Output:
        (cm, cp, fm, fp) batch file paths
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


def run_numpoten(batch_files) -> None:
    """
    Goal:
        Execute numpoten runs for all batch inputs.
    Input:
        batch_files (list|dict)->batch file paths
    Output:
        None
    """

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
            sp.run([exe], stdin=f, cwd=RAD_dir, check=True)


def compute_fermi_function(rN: float):
    """
    Goal:
        Compute numerical Fermi function from RADIAL wavefunction outputs.
    Input:
        rN (float)->radius [a.u.]
    Output:
        (F, E)->arrays
    """

    wf_dir = os.path.join(out_dir, "wf")

    def E_of(f):
        with open(f) as file:
            for ln in file:
                if "Free state" in ln and "E=" in ln:
                    m = re.search(r"E=\s*([+-]?\d+(?:\.\d+)?[Ee][+-]?\d+)", ln)
                    if m:
                        return float(m.group(1))
        return None

    def PQ(f):
        r, P, Q = np.loadtxt(f, usecols=(0, 1, 2), unpack=True)
        return float(CubicSpline(r, P, extrapolate=False)(rN)), float(
            CubicSpline(r, Q, extrapolate=False)(rN)
        )

    def collect(tag):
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
        current_on = 2 * cm[i][1] * cp[i][2]
        density_off = fm[i][1] ** 2 + fp[i][2] ** 2
        F.append(density_on / density_off if density_off != 0 else np.nan)
        E.append(current_on / density_off if density_off != 0 else np.nan)

    return np.array(F), np.array(E)
