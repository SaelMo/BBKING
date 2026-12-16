import os
import re
import subprocess as sp
from pathlib import Path
from typing import Any

import numpy as np

from helpers.constants import RAD_dir, out_dir

DHFS_dir = Path(RAD_dir) / "DHFS"
zfiles_dir = DHFS_dir / "Zfiles"

def generate_neutral_gs() -> None:
    """Generate the neutral ground-state DHFS Z-files.

    This routine builds inputs for atomic numbers Z = 1 through Z = 103.
    It is normally run once before DHFS calculations begin.

    Raises
    ------
    RuntimeError
        If ``build_Zfiles.exe`` exits unsuccessfully.
    """
    check_zfliles() # check if all Zfiles are present, if not, generate them
    zfiles_dir.mkdir(parents=True, exist_ok=True)
    exe = os.path.join(DHFS_dir, "build_Zfiles.exe")

    result = sp.run(
        [exe],
        cwd=zfiles_dir,
        capture_output=True,
        text=True,
    )

    if result.returncode != 0:
        raise RuntimeError(
            f"build_Zfiles.f failed for with exit code "
            f"{result.returncode}\n"
            f"stdout:\n{result.stdout}\n"
            f"stderr:\n{result.stderr}"
        )
    print("build_Zfiles.f ran successfully.")
    
def parent_input(cnf: dict[str, Any]) -> str:
    """Build the DHFS input text for the neutral parent atom.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration containing the proton and nucleon numbers.

    Returns
    -------
    str
        DHFS input text with the C4 nucleon-number field updated.
    """
    path = zfiles_dir / f"Z{cnf['proton_number']:03d}.in"
    lines = path.read_text().splitlines()
    lines = [f"C4 ({cnf['nucleon_number']:9.4f})" if line.startswith("C4") else line for line in lines]
    text = "\n".join(lines) + "\n"

    return text

def daughter_input(cnf: dict[str, Any]) -> str:
    """Build the DHFS input text for the doubly ionized daughter atom.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration containing project and nuclear data.

    Returns
    -------
    str
        DHFS input text for the daughter configuration.

    Notes
    -----
    The DHFS input has the following shape:
    
    C1 (                          4x,A60                              )  Title
    C2 (A2, I3, I3)         Chemical symbol, atomic number Z, number of shells
    C3+(I2,I2,I2, F6.3 )                           n, l, 2j, occupation number
    C4 (   F9.6  )                                   Aw (atomic weight, g/mol)
    C5 (   F9.6  )            Exchange parameter (1.5, Slater; 1.0, Kohn-Sham)
    C6 (   F9.6  )               RN, outer radius; -Rws for Wigner-Seitz atoms
    C7 ( I4 ,A2)          Number of radial grid points, energy unit (Eh or Ry)
    C8 Compton                       Compute shell Compton profiles (optional)

    only the bracketed terms after C1-8 are needed.

    """

    def read_daughter_element(Z: int) -> str:
        """Read the element symbol for a nuclear charge from the Z-file."""
        with open(zfiles_dir / f"Z{Z:03d}.in") as f:
            element = next(line[4:6] for line in f if line.startswith("C2"))
        return element

    def read_neutral_shells(n_electrons: int) -> list[tuple[int, int, int, float]]:
        """Read neutral shell quantum numbers and occupations from a Z-file."""
        shells = []
        with open(zfiles_dir / f"Z{n_electrons:03d}.in") as f:
            for line in f:
                if line.startswith("C3"):
                    n = int(line[4:6])
                    l = int(line[7:9])  # noqa: E741
                    twoj = int(line[10:12])
                    occ = float(line[13:19])
                    shells.append((n, l, twoj, occ))
        return shells

    title = cnf["project_name"][:60]  # max title is 60 characters long
    Z_nuc = abs(cnf["Zd"])  # daughter nuclear charge
    n_el = cnf["proton_number"]  # parent electrons
    shells = read_neutral_shells(n_el)

    element = read_daughter_element(Z_nuc)
    lines = [
        f"C1 ({title})",
        f"C2 ({element:2s},{Z_nuc:3d},{len(shells):3d})",
        *[f"C3 ({n:2d},{L:2d},{twoj:2d},{occ:6.3f})" for n, L, twoj, occ in shells],
        f"C4 ({cnf['nucleon_number']:9.4f})",
        f"C5 ({1.5:9.4f})",
        f"C6 ({75.0:9.4f})",
        f"C7 ({1000:4d},Eh)",
    ]
    text = "\n".join(lines) + "\n"

    return text

def run_dhfs(cnf: dict[str, Any], input: str) -> Path:
    """Run DHFS for a supplied neutral-parent or daughter input.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration containing the project name.
    input : str
        Complete DHFS input text.

    Returns
    -------
    pathlib.Path
        Directory containing the DHFS output.

    Raises
    ------
    RuntimeError
        If DHFS does not complete successfully.
    ValueError
        If the input is neither neutral nor a doubly ionized daughter.
    """
    def _input_label(input: str) -> str:
        """Identify a neutral parent or doubly ionized daughter from DHFS input."""
        lines = input.splitlines()
        c2 = next(line for line in lines if line.startswith("C2"))

        Z = int(c2[7:10])
        n_shells = int(c2[11:14])

        # DHFS generates a neutral configuration internally when n_shells <= 0.
        n_electrons = (
            float(Z)
            if n_shells <= 0
            else sum(float(line[13:19]) for line in lines if line.startswith("C3"))
        )

        charge = Z - n_electrons

        if np.isclose(charge, 0.0, rtol=0.0, atol=1e-6):
            return "parent"

        if np.any(
            np.isclose(
                charge, [1.0, 2.0], rtol=0.0, atol=1e-6
            )  # check for both single and double beta minus decay
        ):
            return "daughter"

        raise ValueError(
            f"Expected a neutral parent or doubly ionized daughter; "
            f"found Z={Z}, N_e={n_electrons:g}, charge={charge:g}."
        )

    label = _input_label(input)
    run_dir = Path(out_dir) / f"temp_dhfs_{cnf['project_name']}" / f"{label}"
    run_dir.mkdir(parents=True, exist_ok=True)
    exe = (DHFS_dir / "dhfs.exe").resolve()

    result = sp.run(
        [exe],
        input=input,
        cwd=run_dir,
        capture_output=True,
        text=True,
    )

    if (
        result.returncode != 0
        or "Self-consistent calculation completed" not in result.stdout
    ):
        raise RuntimeError(
            f"DHFS ({label}) failed with exit code {result.returncode}\n"
            f"stdout:\n{result.stdout}\n"
            f"stderr:\n{result.stderr}"
        )
    print(f"DHFS ({label}) ran successfully.")
    return run_dir


def read_wf(run_dir: str | Path) -> dict[tuple[int, int], dict[str, np.ndarray]]:
    """Read DHFS bound orbitals keyed by ``(n, kappa)``.

    Parameters
    ----------
    run_dir : str or pathlib.Path
        DHFS output directory containing ``rwavefcts.dat``.

    Returns
    -------
    dict[tuple[int, int], dict[str, numpy.ndarray]]
        Bound orbitals with radius  and radial-component arrays.

    Raises
    ------
    ValueError
        If the wavefunction file is missing orbital data or malformed.
    """
    path = Path(run_dir) / "rwavefcts.dat"
    blocks = {}
    key = None

    with path.open() as stream:
        for raw_line in stream:
            line = raw_line.strip()
            match = re.match(r"#\s+(\d{6})\s+Shell:", line)

            if match:
                code = int(match.group(1))
                n = code // 10000
                ell = (code % 10000) // 100
                two_j = code % 100
                kappa = (two_j + 1) * (2 * ell - two_j) // 2

                key = (n, kappa)
                if key in blocks:
                    raise ValueError(f"Duplicate orbital {key} in {path}.")

                blocks[key] = []

            elif line and not line.startswith("#"):
                if key is None:
                    raise ValueError(
                        f"Wavefunction data before an orbital header in {path}."
                    )

                blocks[key].append(
                    [float(value.replace("D", "E")) for value in line.split()]
                )

    orbitals = {}
    for key, rows in blocks.items():
        data = np.asarray(rows, dtype=float)
        if data.ndim != 2 or data.shape[1] != 3:
            raise ValueError(f"Invalid wavefunction data for orbital {key} in {path}.")

        orbitals[key] = {
            "r_au": data[:, 0],
            "P": data[:, 1],
            "Q": data[:, 2],
        }

    if not orbitals:
        raise ValueError(f"No bound orbitals found in {path}.")

    return orbitals


def prepare_bound_wf(
    cnf: dict[str, Any],
) -> tuple[
    dict[tuple[int, int], dict[str, np.ndarray]],
    dict[tuple[int, int], dict[str, np.ndarray]],
]:
    """Run DHFS and return initial and final bound orbitals.

    Parameters
    ----------
    cnf : dict[str, Any]
        Calculation configuration.

    Returns
    -------
    tuple[dict, dict]
        Initial- and final-state bound-orbital dictionaries.
    """
    initial_dir = run_dhfs(cnf, parent_input(cnf))
    final_dir = run_dhfs(cnf, daughter_input(cnf))

    initial_orbitals = read_wf(initial_dir)
    final_orbitals = read_wf(final_dir)

    return initial_orbitals, final_orbitals


def check_zfliles() -> None:
    """Check for the neutral Z-files and generate them when absent."""
    expected_files = [zfiles_dir / f"Z{z:03}.in" for z in range(1, 104)]
    if not all(path.is_file() for path in expected_files):
        print("Neutral ground state wavefunctions haven't been generated yet.")
        print("Running 'build_Zfiles.f' now.")

        generate_neutral_gs()
