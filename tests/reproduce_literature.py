# code to reproduce values from the literature
import json
import os
import shutil
import sys
from copy import deepcopy
from itertools import product
from pathlib import Path

import numpy as np

import main
from helpers.constants import hbar, sectoyr

PROJECT_ROOT = (
    Path(__file__).resolve().parents[1]
)  # Allow importing BBKING modules regardless of the working directory.
sys.path.insert(0, str(PROJECT_ROOT))


def load_json(filename):
    with open(filename) as f:
        d = json.load(f)
    return d


def _generate_test_json(cnf):
    filename = cnf["output_folder"] + f"/INPUT_{cnf['project_name']}.json"
    with open(filename, "w") as fp:
        json.dump(cnf, fp)
    return filename


def run_BBKING(input_file):
    old_stdout = sys.stdout  # backup old stdout and argv
    old_argv = sys.argv

    with open(os.devnull, "w") as sink:
        try:
            sys.stdout = sink  # make new stdout and argv to mute BBKING prints
            sys.argv = ["main.py", "--config", str(input_file)]
            main.main()
        finally:
            sys.stdout = old_stdout  # go back to old stdout and argv
            sys.argv = old_argv


def rel_dev(comp, ref):
    comp, ref = np.broadcast_arrays(
        np.asarray(comp, dtype=float),
        np.asarray(ref, dtype=float),
    )

    result = np.full(comp.shape, np.nan)

    valid = np.isfinite(comp) & np.isfinite(ref) & (ref > 0)

    np.divide(comp, ref, out=result, where=valid)

    return 100.0 * (result - 1.0)


def compare_to_literature(x, y, x_lit, y_lit):
    """
    Compare a BBKING distortion curve against literature values.

    Returns numerical error metrics and point-by-point residuals.
    Residuals are expressed in percentage points.
    """

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x_lit = np.asarray(x_lit, dtype=float)
    y_lit = np.asarray(y_lit, dtype=float)

    valid = np.isfinite(x) & np.isfinite(y)

    x_model = x[valid]
    y_model = y[valid]

    order = np.argsort(x_model)
    x_model = x_model[order]
    y_model = y_model[order]

    if np.any(np.diff(x_model) <= 0):
        raise ValueError("Model energy grid must be strictly increasing.")

    valid_lit = np.isfinite(x_lit) & np.isfinite(y_lit)
    x_lit = x_lit[valid_lit]
    y_lit = y_lit[valid_lit]

    # Do not extrapolate beyond the BBKING energy grid.
    inside = (x_lit >= x_model[0]) & (x_lit <= x_model[-1])

    x_lit = x_lit[inside]
    y_lit = y_lit[inside]

    if len(x_lit) == 0:
        raise ValueError("No literature points inside model energy range.")

    y_interpolated = np.interp(
        x_lit,
        x_model,
        y_model,
    )

    residuals = y_interpolated - y_lit

    metrics = {
        "bias_pp": np.mean(residuals),
        "MAE_pp": np.mean(np.abs(residuals)),
        "RMSE_pp": np.sqrt(np.mean(residuals**2)),
        "max_abs_pp": np.max(np.abs(residuals)),
    }

    return metrics, residuals, x_lit


def validate_fermi_func_single_case(main_path, input_params, validation, case="A"):
    case_settings = {
        "A": {
            "electrostatic_model": "analytical_fermi",
            "full_pr": False,
        },
        "B": {
            "electrostatic_model": "analytical_fermi",
            "full_pr": True,
        },
        "C": {
            "electrostatic_model": "finite_size_tf_fermi",
            "full_pr": False,
        },
        "DHFS": {"electrostatic_model": "DHFS", "full_pr": False},
    }

    reference_paths = {
        "A": ("nitescu_etal_(2021)", "phase_space_factors_A"),
        "B": ("nitescu_etal_(2021)", "phase_space_factors_B"),
        "C": ("nitescu_etal_(2021)", "phase_space_factors_C"),
        "DHFS": ("nitescu_etal_(2025)", "phase_space_factors_DHFS"),
    }

    try:
        case_config = case_settings[case]
        source_key, factors_key = reference_paths[case]
    except KeyError as exc:
        raise ValueError("case must be 'A', 'B', 'C', or 'DHFS'.") from exc

    cnf = deepcopy(input_params)
    main_path = Path(main_path)

    cnf["project_name"] = (
        f"{cnf['interaction']}_BBKING_fermi_func_case_{case}_validation"
        f"_Z_{cnf['proton_number']}_A_{cnf['nucleon_number']}"
    )
    cnf["output_folder"] = str(main_path)
    cnf["output_mode"] = ["PSFs", "ang_cor"]
    cnf["nuclear_order"] = 2
    cnf.update(case_config)

    # Compare without corrections absent from these benchmarks.
    cnf.update(
        {
            "radiative_correction": False,
            "pion_exchange": False,
            "weak_magnetism": False,
            "double_fermi": False,
            "hard_radcorr": False,
            "exchange_correction": False,
        }
    )

    filename = _generate_test_json(cnf)
    run_BBKING(filename)

    output = load_json(main_path / f"scalars_{cnf['project_name']}.json")[
        "phase_space_factors"
    ]

    computed = {psf["order"]: psf["value_MeV"] / (hbar * sectoyr) for psf in output}

    try:
        reference = validation[source_key][factors_key]["values_yr_inv"]
    except KeyError as exc:
        raise ValueError(
            f"No literature reference for case {case!r} "
            f"(dataset {source_key!r}, field {factors_key!r}) "
            "in this isotope's data."
        ) from exc

    return {
        order: rel_dev(computed[order], value) for order, value in reference.items()
    }


def validate_fermi_func_all_cases(main_path, input_params, literature):
    deviations = {}
    temporary_path = Path(main_path) / "tmp"
    temporary_path.mkdir(exist_ok=False)

    print("\nFermi function validation:", "\n-------------------------------")

    try:
        for case in ("A", "B", "C"):
            deviations[case] = validate_fermi_func_single_case(
                temporary_path,
                input_params,
                literature,
                case=case,
            )

            print(f"\nCase {case}:")
            for order, deviation in deviations[case].items():
                print(f"{order:>6}: {deviation:+.4f}%")

            if (
                deviations[case].items()
                and max(abs(d) for d in deviations[case].values()) > 1.0
            ):
                raise ValueError(f"Fermi function validation failed for case: {case}.")
            else:
                print(f"\nFermi function validation passed for case: {case}.")
        return deviations
    finally:
        shutil.rmtree(temporary_path)


def validate_fermi_func_DHFS(main_path, input_params, literature):
    deviations = {}
    temporary_path = Path(main_path) / "tmp"
    temporary_path.mkdir(exist_ok=False)
    print("\nFermi function validation:", "\n-------------------------------")
    try:
        case = "DHFS"
        deviations[case] = validate_fermi_func_single_case(
            temporary_path,
            input_params,
            literature,
            case=case,
        )

        print(f"\nCase {case}:")
        for order, deviation in deviations[case].items():
            print(f"{order:>6}: {deviation:+.4f}%")

        if (
            deviations[case].items()
            and max(abs(d) for d in deviations[case].values()) > 1.0
        ):
            raise ValueError(f"Fermi function validation failed for case: {case}.")
        else:
            print(f"\nFermi function validation passed for case: {case}.")
        return deviations
    finally:
        shutil.rmtree(temporary_path)


def validate_radiative_corrections(main_path, input_params, literature):
    cnf = deepcopy(input_params)
    temporary_path = Path(main_path) / "tmp"
    temporary_path.mkdir(exist_ok=False)

    cnf["output_folder"] = str(temporary_path)
    cnf["electrostatic_model"] = "analytical_fermi"  # Used by de Vries et al
    cnf["nuclear_model"] = "NSM_menen_2018"  # Used by de Vries et al
    cnf["full_pr"] = False
    cnf["output_mode"] = ["dGamma/dTee_normalised"]
    cnf.update(
        {
            "delta0": 1.0,
            "delta2": 1.0,
            "pion_exchange": False,
            "weak_magnetism": False,
            "double_fermi": False,
            "hard_radcorr": False,
            "exchange_correction": False,
        }
    )

    orders = [0, 1]
    radiative = [False, True]

    Tee_lit = literature["de_vries_etal_(2026)"]["spectral_distortions"]["Tee"]
    dS_rad_lit = literature["de_vries_etal_(2026)"]["spectral_distortions"]["dS"][
        "alpha_photon_escapes"
    ]

    try:
        spectra = {}

        for order in orders:
            for rad in radiative:
                project_name = (
                    f"{cnf['interaction']}_BBKING_radcorr_validation"
                    f"_Z_{cnf['proton_number']}_A_{cnf['nucleon_number']}"
                    f"_order_{order}_radcorr_{rad}"
                )

                cnf.update(
                    {
                        "nuclear_order": order,
                        "radiative_correction": rad,
                        "project_name": project_name,
                    }
                )

                filename = _generate_test_json(cnf)
                run_BBKING(filename)

                spectrum = np.loadtxt(
                    temporary_path / f"spectrum_{project_name}_normalised.csv",
                    delimiter=",",
                    skiprows=1,
                )
                Q = load_json(temporary_path / f"config_{project_name}.json")["Q"]

                tee = spectrum[:, 0] * Q
                shape = spectrum[:, 1]

                spectra[(order, rad)] = (tee, shape)

        Tee_0, S_0 = spectra[(0, False)]
        Tee_rad, S_rad = spectra[(1, True)]

        if Tee_0.shape != Tee_rad.shape or not np.allclose(
            Tee_0, Tee_rad, rtol=0.0, atol=1e-12
        ):
            raise ValueError(
                "Radiative-on and radiative-off spectra use different energy grids."
            )

        dS_rad = rel_dev(S_rad, S_0)

        metrics_rad, residuals_rad, _ = compare_to_literature(
            Tee_rad, dS_rad, Tee_lit, dS_rad_lit
        )

        validation_tolerance_pp = 1.0

        print("\nRadiative corrections validation:\n---------------------------------")

        print("\nRadiative corrections:")
        for name, value in metrics_rad.items():
            print(f"{name:>20}: {value:+.6f} pp")

        # Check that all metrics are finite.
        metrics_finite = np.all(np.isfinite(list(metrics_rad.values())))

        if metrics_rad["max_abs_pp"] > validation_tolerance_pp:
            raise ValueError(
                "Radiative corrections validation failed: "
                f"maximum residual of {metrics_rad['max_abs_pp']:.6f} pp "
                f"exceeds tolerance of {validation_tolerance_pp:.2f} pp."
            )

        print(
            f"\nRadiative corrections validation passed "
            f"(maximum residual < {validation_tolerance_pp:.2f} pp)."
        )

        if not metrics_finite:
            raise ValueError(
                "Radiative corrections validation failed: non-finite metrics encountered."
            )
        return metrics_rad, residuals_rad
    finally:
        shutil.rmtree(temporary_path)


def validate_chiral_corrections(main_path, input_params, literature):

    main_path = Path(main_path)
    temporary_path = main_path / "tmp"
    temporary_path.mkdir(exist_ok=False)

    try:
        cnf = deepcopy(input_params)

        cnf.update(
            {
                "output_folder": str(temporary_path),
                "electrostatic_model": "analytical_fermi",
                "full_pr": False,
                "nuclear_order": 2,
                "output_mode": ["T1/2"],
                # Disable corrections absent from the benchmark.
                "radiative_correction": False,
                "hard_radcorr": False,
                "pion_exchange": False,
                "weak_magnetism": False,
                "double_fermi": False,
                "exchange_correction": False,
            }
        )
        cnf["delta0"] = 1.0
        cnf["delta2"] = 1.0

        nuclear_models = [
            "QRPA_simko_2018",
            "NSM_menen_2018",
        ]

        correction_cases = {
            "T_0": {
                "pion_exchange": False,
                "weak_magnetism": False,
                "double_fermi": False,
            },
            "T_pi": {
                "pion_exchange": True,
                "weak_magnetism": False,
                "double_fermi": True,
            },
            "T_wm": {
                "pion_exchange": False,
                "weak_magnetism": True,
                "double_fermi": False,
            },
            "T_chi": {
                "pion_exchange": True,
                "weak_magnetism": True,
                "double_fermi": True,
            },
        }

        # Retrieve Table 2 reference half-lives.
        reference = literature["el_morabit_etal_(2024)"]["decay_rates"]["values_yr"]

        results = {}

        print("\nChiral corrections validation:\n--------------------------------")

        for model, (case, corrections) in product(
            nuclear_models,
            correction_cases.items(),
        ):
            project_name = (
                f"{cnf['interaction']}_BBKING_chiral_validation"
                f"_Z_{cnf['proton_number']}"
                f"_A_{cnf['nucleon_number']}"
                f"_model_{model}_{case}"
            )

            cnf.update(
                {
                    "nuclear_model": model,
                    "project_name": project_name,
                    **corrections,
                }
            )

            filename = _generate_test_json(cnf)
            run_BBKING(filename)

            scalar_file = temporary_path / f"scalars_{project_name}.json"

            scalar_output = load_json(scalar_file)

            # Extract BBKING half-life, in years.
            computed = scalar_output["decay_observables"]["half_life_yr"]

            expected = reference[model][case]

            # Calculate relative deviation.
            deviation = float(rel_dev(computed, expected))

            results[(model, case)] = {
                "T_half_BBKING_yr": computed,
                "T_half_literature_yr": expected,
                "deviation_percent": deviation,
            }

        # Print results, grouped by nuclear model.
        for model in nuclear_models:
            print(f"\n{model}:")

            for case in correction_cases:
                result = results[(model, case)]

                print(
                    f"{case:>5}: "
                    f"BBKING = {result['T_half_BBKING_yr'] / 1e21:.4f}, "
                    f"Literature = {result['T_half_literature_yr'] / 1e21:.4f}, "
                    f"Deviation = {result['deviation_percent']:+.4f}%"
                )

        # Pass/fail validation.
        validation_tolerance_percent = 1.0

        failures = {
            key: result["deviation_percent"]
            for key, result in results.items()
            if (
                not np.isfinite(result["deviation_percent"])
                or abs(result["deviation_percent"]) >= validation_tolerance_percent
            )
        }

        if failures:
            print("\nFailed comparisons:")

            for (model, case), deviation in failures.items():
                print(f"{model:>20} | {case:>6}: {deviation:+.4f}%")

            raise ValueError(
                "Chiral corrections validation failed: "
                f"{len(failures)}/{len(results)} comparisons "
                f"exceed the {validation_tolerance_percent:.2f}% tolerance."
            )

        print(
            f"\nChiral corrections validation passed "
            f"(all {len(results)} comparisons within "
            f"{validation_tolerance_percent:.2f}%)."
        )

        return results

    finally:
        shutil.rmtree(temporary_path)


def validate_exchange_corrections(main_path, input_params, literature):
    source_key = "nitescu_etal_(2025)"

    print("\nExchange corrections validation:\n--------------------------------")

    try:
        reference_dhfs = literature[source_key]["phase_space_factors_DHFS"][
            "values_yr_inv"
        ]
        reference_exchange = literature[source_key]["phase_space_factors_exchange"][
            "values_yr_inv"
        ]
    except KeyError as exc:
        raise ValueError(
            f"No exchange reference (dataset {source_key!r}) in this isotope's data."
        ) from exc

    if reference_dhfs.keys() != reference_exchange.keys():
        raise ValueError("DHFS and exchange references must contain the same orders.")

    temporary_path = Path(main_path) / "tmp"
    temporary_path.mkdir(exist_ok=False)

    try:
        cnf = deepcopy(input_params)
        cnf.update(
            {
                "output_folder": str(temporary_path),
                "electrostatic_model": "DHFS",
                "full_pr": False,
                "nuclear_order": 2,
                "output_mode": ["PSFs"],
                # Disable corrections absent from the benchmark.
                "radiative_correction": False,
                "pion_exchange": False,
                "weak_magnetism": False,
                "double_fermi": False,
                "hard_radcorr": False,
            }
        )

        computed = {}

        for exchange in (False, True):
            project_name = (
                f"{cnf['interaction']}_BBKING_exchange_validation"
                f"_Z_{cnf['proton_number']}_A_{cnf['nucleon_number']}"
                f"_exchange_{exchange}"
            )

            cnf.update(
                {
                    "exchange_correction": exchange,
                    "project_name": project_name,
                }
            )

            filename = _generate_test_json(cnf)
            run_BBKING(filename)

            output = load_json(temporary_path / f"scalars_{project_name}.json")[
                "phase_space_factors"
            ]

            computed[exchange] = {
                psf["order"]: psf["value_MeV"] / (hbar * sectoyr) for psf in output
            }

        # Absolute agreement with the DHFS and exchange rows.
        deviations = {
            "DHFS": {
                order: float(rel_dev(computed[False][order], ref))
                for order, ref in reference_dhfs.items()
            },
            "Exchange": {
                order: float(rel_dev(computed[True][order], ref))
                for order, ref in reference_exchange.items()
            },
        }

        # Exchange-induced shift, computed from BBKING and from the literature.
        shifts = {}
        for order in reference_dhfs:
            bbking_shift = float(rel_dev(computed[True][order], computed[False][order]))
            literature_shift = float(
                rel_dev(reference_exchange[order], reference_dhfs[order])
            )
            shifts[order] = {
                "BBKING_%": bbking_shift,
                "literature_%": literature_shift,
                "difference_pp": bbking_shift - literature_shift,
            }

        for label, case_deviations in deviations.items():
            print(f"\n{label}:")
            for order, deviation in case_deviations.items():
                print(f"{order:>6}: {deviation:+.4f}%")

        print("\nExchange shift (exchange on vs off):")
        for order, shift in shifts.items():
            print(
                f"{order:>6}: BBKING = {shift['BBKING_%']:+.3f}%, "
                f"Literature = {shift['literature_%']:+.3f}%, "
                f"Difference = {shift['difference_pp']:+.3f} pp"
            )

        # The effect is 1-2%, so the tolerances must be tighter than for the
        # Fermi-function benchmarks. Absent exchange would fail both checks.
        validation_tolerance_percent = 0.25
        shift_tolerance_pp = 0.15

        failures = []

        for label, case_deviations in deviations.items():
            for order, deviation in case_deviations.items():
                if (
                    not np.isfinite(deviation)
                    or abs(deviation) >= validation_tolerance_percent
                ):
                    failures.append(f"{label} {order}: {deviation:+.4f}%")

        for order, shift in shifts.items():
            if (
                not np.isfinite(shift["difference_pp"])
                or abs(shift["difference_pp"]) >= shift_tolerance_pp
            ):
                failures.append(f"Shift {order}: {shift['difference_pp']:+.4f} pp")

        if failures:
            print("\nFailed comparisons:")
            for failure in failures:
                print(f"  {failure}")

            raise ValueError(
                "Exchange corrections validation failed: "
                f"{len(failures)} comparison(s) outside tolerance "
                f"({validation_tolerance_percent:.2f}% absolute, "
                f"{shift_tolerance_pp:.2f} pp shift)."
            )

        print(
            f"\nExchange corrections validation passed "
            f"(absolute < {validation_tolerance_percent:.2f}%, "
            f"shift < {shift_tolerance_pp:.2f} pp)."
        )

        return deviations, shifts

    finally:
        shutil.rmtree(temporary_path)


if __name__ == "__main__":
    main_path = Path(__file__).resolve().parent

    isotope = "Xe_136"

    filename = main_path / "literature_values.json"
    literature = load_json(filename)[isotope]

    filename = main_path / "isotopes" / f"{isotope}_test.json"
    input_params = load_json(filename)

    # validate_fermi_func_all_cases(main_path, input_params, literature)
    validate_radiative_corrections(
        main_path, input_params, literature
    )  # validated with Xe-136
    validate_chiral_corrections(
        main_path, input_params, literature
    )  # validated with  Xe-136

    isotope = "Mo_100"

    filename = main_path / "literature_values.json"
    literature = load_json(filename)[isotope]

    filename = main_path / "isotopes" / f"{isotope}_test.json"
    input_params = load_json(filename)

    validate_fermi_func_DHFS(
        main_path, input_params, literature
    )  # validated with Mo-100
    validate_exchange_corrections(
        main_path, input_params, literature
    )  # validated with Mo-100
