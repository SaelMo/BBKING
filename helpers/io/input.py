import argparse
import json
import os
from pathlib import Path
from typing import Any

import numpy as np


def parse_args() -> argparse.Namespace:
    """
    Parse command-line arguments for BBKING.

    Returns
    -------
    argparse.Namespace
        Parsed command-line arguments. The namespace contains ``config``,
        which is the path supplied through the ``--config`` argument, or
        ``None`` if that option was omitted. Although omission is accepted
        while parsing, a configuration path is required to run BBKING.
    """
    parser = argparse.ArgumentParser(description="Load a JSON configuration file.")
    parser.add_argument(
        "--config",
        type=Path,
        help="Path to the JSON configuration file",
    )

    return parser.parse_args()


def load_config() -> dict[str, Any]:
    """
    Load and parse the JSON configuration file specified on the command line.

    Returns
    -------
    dict
        Parsed configuration dictionary. The additional key
        ``"json_filename"`` contains the name of the configuration file.

    Raises
    ------
    ValueError
        If the configuration path does not refer to an existing JSON file or
        if the file contains invalid JSON.
    AttributeError
        If ``--config`` is omitted. Pass ``--config PATH`` when running
        BBKING.

    Notes
    -----
    Relative configuration paths are interpreted from the process's current
    working directory.
    """
    args = parse_args()
    p = args.config

    if p.suffix.lower() != ".json" or not p.is_file():
        raise ValueError(f"invalid input file: {p}")
    try:
        with open(p) as f:
            cnf = json.load(f)
    except json.JSONDecodeError as e:
        raise ValueError(f"invalid JSON in {p}") from e
    cnf["json_filename"] = p.name

    return cnf


def validate_config(cnf: dict[str, Any]) -> None:
    """
    Validate and normalise a BBKING configuration dictionary.

    The configuration is modified in place. This function validates the
    nuclear model, interaction, isotope identifiers, nuclear radius,
    electrostatic model, custom input files, output modes, correction flags,
    and other numerical settings. It also applies defaults and normalises
    selected values, including ``project_name``, ``output_folder``,
    ``kappa``, ``energy_bin_width``, and ``debug``.

    Parameters
    ----------
    cnf : dict
        BBKING configuration dictionary. The dictionary is expected to contain
        the configuration fields required by the selected calculation.

    Returns
    -------
    None
        The validated configuration is modified in place.

    Raises
    ------
    ValueError
        If a configuration value is invalid, required data are missing, an
        unsupported model or interaction is selected, or a custom input file
        has an invalid format.
    TypeError
        If a configuration value has an invalid type.
    PermissionError
        If the output directory cannot be created or is not writable.
    FileNotFoundError
        If a configured custom input file does not exist.

    Notes
    -----
    Passing validation does not guarantee that every accepted option can run
    through the full calculation pipeline. Only the ``"2nbb"`` interaction
    is implemented; the mapping form of ``nuclear_model`` and the
    ``"custom_fermi"`` electrostatic model are accepted here but are not
    currently supported by the corresponding setup routines. Numeric
    ``rN`` values must be floats when running the calculation; an integer
    passes this validator but is rejected by ``setup_nuclear``.
    """

    # project name

    project_name = str(cnf.get("project_name") or Path(cnf["json_filename"]).stem)
    cnf["project_name"] = project_name

    # output folder

    if not cnf.get("output_folder"):
        raise ValueError("output_folder is required")
    out = Path(cnf["output_folder"]).expanduser().resolve()
    try:
        out.mkdir(parents=True, exist_ok=True)
    except Exception as e:
        raise PermissionError(f"cannot create output_folder: {out}") from e
    if not out.is_dir() or not os.access(out, os.W_OK):
        raise PermissionError(f"output_folder not writable: {out}")
    cnf["output_folder"] = out

    # nuclear_model

    nuclear_model = cnf["nuclear_model"]
    if isinstance(nuclear_model, str):
        if nuclear_model not in (
            "pnQRPA_suhon_2015",
            "NSM_menen_2018",
            "QRPA_simko_2018",
            "IBM_kotil_2013",
        ):
            raise ValueError(f"invalid nuclear_model: {nuclear_model}")
    elif isinstance(nuclear_model, dict):
        required = {"gA", "MGT1", "Q"}
        missing = required - nuclear_model.keys()

        if missing:
            raise ValueError(
                f"nuclear_model is missing required keys: {', '.join(sorted(missing))}"
            )
    else:
        raise ValueError(f"invalid nuclear_model: {nuclear_model}")
    # nuclear identifier

    if str(cnf["interaction"]) not in (
        "2nbb",
        "ECEC",
        "2nbbg",
        "ECb+",
        "2nb+b+",
        "0nbb",
        "0nbbMAJ1",
        "0nbbMAJ2",
        "0nbbMAJ3",
        "0nbbMAJ5",
        "0nbbMAJ7",
    ):
        raise ValueError(f"invalid interaction: {cnf['interaction']}")
    
    if str(cnf["interaction"]) != "2nbb":
        raise ValueError("For version 0.5 only 2νββ has been implemented")
    # proton number

    Z = cnf["proton_number"]
    if type(Z) is not int or Z <= 0:
        raise ValueError(f"invalid proton_number (Z>0): {Z}")
    if Z >= 137:
        raise ValueError(f"proton number too high, Z={Z}, disallowed due to supercritical vacuum.")
    # nucleon number

    A = cnf["nucleon_number"]
    if type(A) is not int or A <= 0:
        raise ValueError(f"invalid nucleon_number (A>0): {A}")
    if A > 294:
        raise ValueError(f"the nucleon number, A={A}, is heavier than Oganesson")
    # nuclear order

    nuclear_order = int(cnf.get("nuclear_order", 0))
    if type(nuclear_order) is not int or nuclear_order not in (0, 1, 2):
        raise ValueError(f"nuclear_order: {nuclear_order}, must be 0 an integer (must be 0, 1, or 2)")
    cnf["nuclear_order"] = nuclear_order
    # nuclear radius, note that this will be unused if the field theory Fermi function is used

    rn = cnf.get("rN", "empirical")
    if isinstance(rn, (int, float)):
        if rn < 0:
            raise ValueError(f"invalid nuclear_radius: {rn}")
        elif rn == 0:
            print("Warning: nuclear_radius is set to zero, may lead to infrared divergence.")
    elif isinstance(rn, str):
        if rn not in ("empirical", "measured"):
            raise ValueError(f"invalid nuclear_radius: {rn}")
    else:
        raise TypeError(f"invalid nuclear_radius type: {type(rn)}")
    cnf["rN"] = rn
    # electrostatic model

    model = str(cnf["electrostatic_model"])
    if (
        model
        not in (
            "analytical_fermi",  # done, handles A by default, if we set full_pr to True, it does case B from N&S
            "radial_fermi",  # done, in close agreement with B, good numerical benchmark
            "finite_size_tf_fermi",  # done, 1.2-0.9% agreement with C
            "custom_potential",
            "custom_fermi",
            "none",
        )
    ):
        raise ValueError(f"invalid electrostatic_model: {model}")
    if model == "custom_potential" and "custom_pot" not in cnf.get("custom_input", {}):
        raise ValueError("custom_potential requires custom_input['custom_pot']")
    if model == "custom_fermi" and "custom_fermi" not in cnf.get("custom_input", {}):
        raise ValueError("custom_fermi requires custom_input['custom_fermi']")
    # kappa

    kappa = cnf.get("kappa", -1)

    if type(kappa) is not int:
        raise TypeError(f"kappa must be an int, got {type(kappa).__name__}")
    if kappa not in (-1, 1, 2):
        raise ValueError(f"invalid kappa: {kappa}, must be -1, 1, or 2")
    cnf["kappa"] = kappa

    # energy bin width

    energy_bin_width = cnf.get("energy_bin_width", 0.1)
    if type(energy_bin_width) not in (int, float) or energy_bin_width <= 0:
        raise ValueError(f"invalid energy_bin_width (must be positive float): {energy_bin_width}")
    cnf["energy_bin_width"] = float(energy_bin_width)

    # custom input files

    allowed_custom = {"custom_pot", "custom_mesh", "custom_energy", "custom_fermi"}
    custom_cols = {
        "custom_pot": 2,
        "custom_mesh": 1,
        "custom_energy": 1,
        "custom_fermi": 2,
    }

    cnf.setdefault("custom_input", {})
    for key, path in cnf.get("custom_input", {}).items():
        if key not in allowed_custom:
            raise ValueError(f"unknown custom input key: {key}")
        if not isinstance(path, str) or not Path(path).is_file():
            raise FileNotFoundError(f"invalid file for {key}: {path}")
        try:
            skiprows = 1 if key in {"custom_pot", "custom_mesh"} else 0 # skip header rows
            data = np.loadtxt(path, delimiter=",", skiprows=skiprows)
        except Exception as e:
            raise ValueError(f"cannot read {key}: {path}") from e
        data = np.atleast_2d(data)
        if data.shape[1] != custom_cols[key] or not np.issubdtype(data.dtype, np.number):
            raise ValueError(
                f"invalid {key} CSV format: expected {custom_cols[key]} numeric columns"
            )
        if key in {"custom_mesh", "custom_energy"} and np.any(data <= 0):
            raise ValueError(f"{key} must contain positive values: {path}")
    # output mode

    output_mode = cnf.get("output_mode", ["T1/2", "dGamma/dTee"])
    if isinstance(output_mode, str):
        output_mode = [output_mode]
    if not isinstance(output_mode, list):
        raise TypeError("output_mode must be list[str]")
    for x in output_mode:
        if str(x) not in (
            "T1/2",
            "dGamma/dTee",
            "dGamma/dTd",
            "dGamma/dTe1",
            "ang_cor",
            "Fermi+V",
            "wavefunctions",
        ):
            raise ValueError(f"invalid output_mode entry: {x}")
    cnf["output_mode"] = output_mode
    # higher-order corrections (optional flags)

    for f in (
        "radiative_correction",
        "double_fermi",
        "chiral_correction",
        "weak_magnetism",
        "hard_radcorr",
        "full_pr",
    ):
        if f not in cnf:
            cnf[f] = False
        elif not isinstance(cnf[f], bool):
            raise TypeError(f"{f} must be bool")
    if cnf["double_fermi"] and not cnf["chiral_correction"]:
        raise ValueError("double_fermi has no effect when chiral_correction is false")
    if (cnf["chiral_correction"] or cnf["weak_magnetism"]) and str(cnf["interaction"]) != "2nbb":
        raise ValueError("chiral_correction and weak_magnetism are only implemented for 2nbb")
    
    if cnf["hard_radcorr"] and kappa != -1:
        raise ValueError("hard_radcorr is only valid for kappa=-1")
    debug = cnf.get("debug", False)

    if "mu" not in cnf:
        cnf["mu"] = False
    elif cnf["mu"] is not False:
        if not isinstance(cnf["mu"], (int, float)):
            raise TypeError("renormalisation scale mu must be a number")

        if not (1.0 <= cnf["mu"] <= 1e3):
            raise ValueError("renormalisation scale mu must lie between 1 and 1000 MeV")

    if cnf["mu"] is not False and not cnf["radiative_correction"]:
        raise ValueError("renormalisation scale mu has no effect when radiative_correction is false")

    if not isinstance(debug, bool):
        raise TypeError(f"'debug' must be a boolean (True/False), got {type(debug).__name__}")
    cnf["debug"] = debug
