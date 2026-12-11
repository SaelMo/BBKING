"""File to check for input configuration"""
import argparse
import json
import os
from collections.abc import Sequence
from logging import warning
from pathlib import Path
from typing import Any

import numpy as np


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """Parse the command-line arguments for a BBKING run.

    Parameters
    ----------
    argv : Sequence[str] or None, optional
        Arguments to parse. If ``None``, arguments are read from
        ``sys.argv``.

    Returns
    -------
    argparse.Namespace
        Parsed arguments. ``config`` is a :class:`pathlib.Path` containing
        the required JSON configuration path.

    Raises
    ------
    SystemExit
        If ``--config`` is omitted or the arguments are invalid.
    """
    parser = argparse.ArgumentParser(description="Load a JSON configuration file.")
    parser.add_argument(
        "--config",
        type=Path,
        required=True,
        help="Path to the JSON configuration file",
    )

    return parser.parse_args(argv)


def load_config(config_path: str | Path) -> dict[str, Any]:
    """Load a BBKING configuration from a JSON file.

    Parameters
    ----------
    config_path : str or pathlib.Path
        Path to the JSON configuration file.

    Returns
    -------
    dict[str, Any]
        Parsed configuration with ``json_filename`` added as the input
        file's basename.

    Raises
    ------
    ValueError
        If the path does not have a ``.json`` extension, the file contains
        invalid JSON, or the JSON value is not an object.
    FileNotFoundError
        If the path does not identify an existing file.
    OSError
        If the file cannot be opened.

    Notes
    -----
    Relative paths are resolved from the process working directory. The file
    is read as UTF-8.
    """
    path = Path(config_path).expanduser()

    if path.suffix.lower() != ".json":
        raise ValueError(f"Configuration file must have a .json extension: {path}")
    if not path.is_file():
        raise FileNotFoundError(f"Configuration file not found: {path}")

    try:
        with path.open(encoding="utf-8") as file:
            config = json.load(file)
    except json.JSONDecodeError as exc:
        raise ValueError(
            f"invalid JSON in {path} at line {exc.lineno}, "
            f"column {exc.colno}: {exc.msg}"
        ) from exc

    if not isinstance(config, dict):
        raise ValueError(f"configuration must be a JSON object: {path}")

    config["json_filename"] = path.name
    return config


def validate_config(cnf: dict[str, Any]) -> None:
    """Validate and normalize a configuration dictionary in place.

    The function applies defaults, resolves ``output_folder`` to an absolute
    path, creates that directory if needed, and checks the configuration
    fields used by the current 2νββ calculation pipeline.

    Parameters
    ----------
    cnf : dict[str, Any]
        Configuration dictionary. Required fields depend on the selected
        calculation and include isotope identifiers, interaction, nuclear
        model, electrostatic model, and output directory.

    Returns
    -------
    None
        The dictionary is updated in place.

    Raises
    ------
    KeyError
        If a directly accessed required configuration key is missing.
    TypeError
        If a checked field has an unsupported type.
    ValueError
        If a field has an unsupported value, a required custom input is
        missing, or an option is incompatible with another option.
    FileNotFoundError
        If a supplied custom input file does not exist.
    PermissionError
        If the output directory cannot be created or is not writable.

    Notes
    -----
    Validation is not a guarantee that every accepted value is supported
    downstream. The current setup pipeline requires ``interaction="2nbb"``
    and a string nuclear-model name. Although validation accepts a mapping
    for ``nuclear_model`` and the ``custom_fermi`` electrostatic option, the
    current setup routines do not implement them. An integer ``rN`` passes
    the numeric check here but is rejected by :func:`main.setup_nuclear`,
    which requires a float radius or a recognized string label.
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
            "NSM_menen_2018",
            "QRPA_simko_2018",
            "IBM_kotil_2013",
            "custom_nme",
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
    interaction = cnf["interaction"]
    if not isinstance(interaction, str):
        raise TypeError("interaction must be a string")
    if interaction not in (
        "2nbb",
        "ECEC",
        "2nbbg",
        "ECb+",
        "0nbb",
    ):
        raise ValueError(f"invalid interaction: {cnf['interaction']}")

    if interaction != "2nbb":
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

    nuclear_order = cnf.get("nuclear_order", 0)
    if type(nuclear_order) is not int:
        raise TypeError(f"nuclear_order must be an int, got {type(nuclear_order).__name__}")
    if nuclear_order not in (0, 1, 2):
        raise ValueError(
            f"nuclear_order: {nuclear_order}, must be 0, 1, or 2"
        )
    cnf["nuclear_order"] = nuclear_order
    # nuclear radius, note that this will be unused if the field theory Fermi function is used

    rn = cnf.get("rN", "empirical")
    if isinstance(rn, (int, float)):
        rn = float(rn)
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
    # Electrostatic model

    model = str(cnf["electrostatic_model"])
    if (
        model
        not in (
            "analytical_fermi",  # done, handles A by default, if we set full_pr to True, it does case B from N&S
            "radial_fermi",  # done, in close agreement with B, good numerical benchmark
            "finite_size_tf_fermi",  # done, 1.2-0.9% agreement with C
            "DHFS", # should be more accurate than finite_size_tf_fermi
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
    # Kappa

    kappa = cnf.get("kappa", -1)

    if type(kappa) is not int:
        raise TypeError(f"kappa must be an int, got {type(kappa).__name__}")
    if kappa not in (-1, 1, 2):
        raise ValueError(f"invalid kappa: {kappa}, must be -1, 1, or 2")
    cnf["kappa"] = kappa

    # Energy bin width

    energy_bin_width = cnf.get("energy_bin_width", 0.1)
    if type(energy_bin_width) not in (int, float) or energy_bin_width <= 0:
        raise ValueError(f"invalid energy_bin_width (must be positive float): {energy_bin_width}")
    cnf["energy_bin_width"] = float(energy_bin_width)

    # Custom input files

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
            skiprows = 1 if key in {"custom_pot", "custom_mesh"} else 0  # skip header rows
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
    # Output mode

    output_mode = cnf.get("output_mode", ["T1/2", "dGamma/dTee"])
    if isinstance(output_mode, str):
        output_mode = [output_mode]
    if not isinstance(output_mode, list):
        raise TypeError("output_mode must be list[str]")
    for x in output_mode:
        if str(x) not in (
            "T1/2", # half-life
            "PSFs", # integrated phase-space factors
            "Gamma", # integrated decay rate
            "dG/dTee", # differential electron spectrum, will return all orders in the simkovic expansion
            "dG/dTee_normalised", # normalised differential electron spectrum
            "dGamma/dTee", # differential decay rate
            "dGamma/dTee_normalised", # normalised differential decay rate
            "ang_cor", # angular correlation H
        ):
            raise ValueError(f"invalid output_mode entry: {x}")
    cnf["output_mode"] = output_mode
    # Higher-order corrections (optional flags)

    for f in (
        "radiative_correction",
        "double_fermi",
        "pion_exchange",
        "weak_magnetism",
        "hard_radcorr",
        "full_pr",
        "exchange_correction",
    ):
        if f not in cnf:
            cnf[f] = False
        elif not isinstance(cnf[f], bool):
            raise TypeError(f"{f} must be bool")
    if cnf["double_fermi"] and not cnf["pion_exchange"]:
        raise ValueError("double_fermi has no effect when pion_exchange is false")
    if (cnf["pion_exchange"] or cnf["weak_magnetism"]) and str(cnf["interaction"]) != "2nbb":
        raise ValueError("pion_exchange and weak_magnetism are only implemented for 2nbb")
    if (cnf["pion_exchange"]) and (cnf["nuclear_model"] == "custom_nme"):
        warning("When using Custom NMEs make sure that the chiral corrections are consistently used, " \
        "experimental values of xi31 and xi51 may already have chiral corrections included.")

    if cnf["hard_radcorr"] and kappa != -1:
        raise ValueError("hard_radcorr is only valid for kappa=-1")
    debug = cnf.get("debug", False)

    if "mu" not in cnf:
        cnf["mu"] = False
    elif cnf["mu"] is not False:
        if type(cnf["mu"]) not in (int, float):
            raise TypeError("renormalisation scale mu must be a number")

        if not (1.0 <= cnf["mu"] <= 1e3):
            raise ValueError("renormalisation scale mu must lie between 1 and 1000 MeV")

    if cnf["mu"] is not False and not cnf["radiative_correction"]:
        raise ValueError(
            "renormalisation scale mu has no effect when radiative_correction is false"
        )

    if not isinstance(debug, bool):
        raise TypeError(f"'debug' must be a boolean (True/False), got {type(debug).__name__}")
    cnf["debug"] = debug
