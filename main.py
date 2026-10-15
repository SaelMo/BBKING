from collections.abc import Callable
from pathlib import Path

import numpy as np

import helpers.electromagnetics.electrostatic_analytical as es_analytical
import helpers.electromagnetics.electrostatic_numerical as es_numerical
import helpers.electromagnetics.radiative_corrections as rad
import helpers.integrand as int
import helpers.io.input as input
import helpers.io.output as output
import helpers.io.plot_generator as plots
import helpers.nuclear.nuclear_chiral as chiral
import helpers.nuclear.nuclear_models as nmodel
import helpers.nuclear.nuclear_radius as nuc_rad


def setup_nuclear(cnf: dict) -> np.ndarray:
    """
    Resolve nuclear inputs and create the electron kinetic-energy grid.

    Parameters
    ----------
    cnf : dict
        Validated BBKING configuration dictionary. The dictionary is updated
        in place with the nuclear radius and nuclear-model quantities.

    Returns
    -------
    numpy.ndarray
        Electron kinetic-energy grid in MeV.

    Raises
    ------
    ValueError
        If `cnf["rN"]` is neither a floating-point radius nor a supported
        radius-model label, or if the resulting nuclear inputs lie outside
        the configured sanity-check ranges.

    Notes
    -----
    When `cnf["rN"]` is `"empirical"` or `"measured"`, it is replaced in
    place by the corresponding nuclear radius in MeV^-1. The selected nuclear
    model adds its returned parameters to `cnf`; the correction setup then
    adds `delta0`, `delta2`, and `kappa_wm`.

    The generated energy grid is written by `output.create_energy_list`.
    """

    # we first set the nuclear radius if it hasn't already

    if isinstance(cnf["rN"], float):
        pass
    elif isinstance(cnf["rN"], str):
        if cnf["rN"] == "empirical":
            cnf["rN"] = nuc_rad.empirical_rn(cnf["nucleon_number"])
        elif cnf["rN"] == "measured":
            cnf["rN"] = nuc_rad.measured_rn(cnf["proton_number"], cnf["nucleon_number"])
        else:
            raise ValueError(f"invalid rN: {cnf['rN']}")
    else:
        raise ValueError(f"invalid rN: {cnf['rN']}")
    # we now set the leading NME and xi_ij values if applicable

    cnf.update(
        getattr(nmodel, cnf["nuclear_model"])(
            cnf["proton_number"],
            cnf["nucleon_number"],
            cnf["interaction"],
            cnf["nuclear_order"],
        )
    )

    # the summed electron kinetic energy integration domain, generates energy_list.csv

    energy = output.create_energy_list(cnf["custom_input"], cnf["Q"], cnf["energy_bin_width"])

    # we perform a last second nuclear sanity check that the values are reasonable

    if not (2 > cnf["gA"] > 0.1):
        raise ValueError(f"invalid gA: {cnf['gA']}, must be between 0.1 and 2")
    if not (5 > cnf["Q"] > 0.01):
        raise ValueError(f"invalid Q: {cnf['Q']}, must be between 0.1 and 5")
    if not (10 > cnf["MGT1"] > 0.01):
        raise ValueError(f"invalid MGT1: {cnf['MGT1']}, must be between 0.01 and 10")
    
    # chiral corrections
    
    cnf["delta0"], cnf["delta2"] = chiral.chiral_corr(cnf)

    return energy


def setup_electromagnetic(
    cnf: dict,
    energy: np.ndarray,
) -> tuple[
    np.ndarray, np.ndarray, Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray] | None, float
]:
    """
    Construct electron electromagnetic factors for the configured model.

    Parameters
    ----------
    cnf : dict
        Validated BBKING configuration dictionary. The daughter charge
        `cnf["Zd"]` is set in place according to the selected interaction.
    energy : numpy.ndarray
        Electron kinetic-energy grid in MeV.

    Returns
    -------
    tuple
        Four-item tuple `(F, E, radiative, gVmu)`:

        * `F`: charge-density electron factors evaluated on `energy`;
        * `E`: current-density electron factors evaluated on `energy`;
        * `radiative`: callable correction factor, or `None` when radiative
          corrections are disabled;
        * `gVmu`: renormalised vector coupling, or `1.0` when radiative
          corrections are disabled.

    Raises
    ------
    ValueError
        If `cnf["electrostatic_model"]` is not a supported electrostatic
        model.

    Notes
    -----
    The available electrostatic models are:

    - `"none"`: free-electron factors, with `F = E = 1`;
    - `"analytical_fermi"`: analytic point-Coulomb Dirac factors;
    - `"radial_fermi"`: numerical point-Coulomb Dirac factors;
    - `"finite_size_tf_fermi"`: numerical finite-size,
      Thomas-Fermi-screened Dirac factors;
    - `"custom_potential"`: numerical factors from a user-provided
      potential and mesh. This option is not currently wired consistently
      through the main configuration path.

    The calculated factors are saved through `output.save_fne`.
    """

    # the daughter charge, capture process only involve negative

    if cnf["interaction"] in [
        "2nbb",
        "0nbb",
        "0nbbMAJ1",
        "0nbbMAJ2",
        "0nbbMAJ3",
        "0nbbMAJ5",
        "0nbbMAJ7",
    ]:
        cnf["Zd"] = -(cnf["proton_number"] + 2)
    elif cnf["interaction"] in ["ECb+"]:
        cnf["Zd"] = cnf["proton_number"]
    elif cnf["interaction"] in ["ECEC"]:
        cnf["Zd"] = -(cnf["proton_number"] - 2)
    elif cnf["interaction"] in ["2nb+b+"]:
        cnf["Zd"] = cnf["proton_number"] - 2
    # if the model is none, the Fermi function is unity and the electrons are free states

    if cnf["electrostatic_model"] == "none":
        F, E = np.ones_like(energy), np.ones_like(energy)
    elif cnf["electrostatic_model"] == "analytical_fermi":
        F, E = es_analytical.analytical_fermi(
            energy,
            cnf["rN"],
            cnf["kappa"],
            cnf["Zd"],
            cnf["hard_radcorr"],
            cnf["full_pr"],
        )
    elif cnf["electrostatic_model"] == "radial_fermi":
        F, E = es_numerical.num_pot(
            T=energy,
            rN=cnf["rN"],
            kappa=cnf["kappa"],
            Z=cnf["Zd"],
            model="radial_fermi",
            custom_potential=None,
            customcsv_mesh=None,
        )
    elif cnf["electrostatic_model"] == "finite_size_tf_fermi":
        F, E = es_numerical.num_pot(
            T=energy,
            rN=cnf["rN"],
            kappa=cnf["kappa"],
            Z=cnf["Zd"],
            model="finite_size_tf_fermi",
            custom_potential=None,
            customcsv_mesh=None,
        )
    # models involving custom numerical potentials

    elif cnf["electrostatic_model"] == "custom_potential":
        custom_input = cnf["custom_input"]
        custom_pot = Path(custom_input["custom_pot"])
        custom_mesh_value = custom_input.get("custom_mesh")
        custom_mesh = Path(custom_mesh_value) if custom_mesh_value else None

        F, E = es_numerical.num_pot(
            energy,
            cnf["rN"],
            cnf["kappa"],
            cnf["Zd"],
            cnf["electrostatic_model"],
            custom_pot,
            custom_mesh,
        )
        # add bound states, analytically already tested to overlap
    else:
        raise ValueError(f"invalid electrostatic_model: {cnf['electrostatic_model']}")
    output.save_fne(energy, F, E)

    ########## radiative corrections, note that mu may differ between electrostatic and radiative ##########

    radiative: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray] | None
    if cnf["radiative_correction"]:
        gV, mu = rad.gV(cnf["Q"], cnf["renormalisation_scale"])

        def _radiative(Ee1, Ee2, y12) -> np.ndarray:
            """Apply the configured Sirlin correction to electron energies and angle."""
            return rad.radiative_correction(Ee1, Ee2, y12, cnf["Q"], mu)

        radiative = _radiative
    else:
        radiative = None
        gV = 1.0

    return F, E, radiative, gV


def setup_integrand(
    cnf: dict,
    energy: np.ndarray,
    F: np.ndarray,
    E: np.ndarray,
    radiative: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray] | None,
    gVmu: float,
) -> tuple[dict[str, float], dict[str, float]]:
    """
    Evaluate the configured two-neutrino double-beta-decay phase-space factors.

    Parameters
    ----------
    cnf : dict
        Validated BBKING configuration dictionary containing the decay Q
        value, nuclear expansion order, and requested output modes.
    energy : numpy.ndarray
        Electron kinetic-energy grid in MeV.
    F : numpy.ndarray
        Charge-density electron factors evaluated on `energy`.
    E : numpy.ndarray
        Current-density electron factors evaluated on `energy`.
    radiative : Callable or None
        Radiative correction factor with signature
        ``radiative(Ee1, Ee2, y12)``. ``None`` disables radiative
        corrections.
    gVmu : float
        Renormalised vector coupling $g_V(mu)$. This is unity when
        radiative corrections are disabled.

    Returns
    -------
    tuple[dict[str, float], dict[str, float]]
        Energy-spectrum phase-space factors `G` and angular-correlation
        phase-space factors `H`. `H` is empty when no angular observable is
        requested.

    Raises
    ------
    NotImplementedError
        If chiral or weak-magnetism corrections are requested together with
        an angular observable.
    """
    modes = {cnf["output_mode"]} if isinstance(cnf["output_mode"], str) else set(cnf["output_mode"])
    if (cnf["chiral_correction"] or cnf["weak_magnetism"]) and (
        {"ang_cor", "dGamma/dTe1dTe2dy12"} & modes
    ):
        raise NotImplementedError(
            "Chiral and weak-magnetism corrections are not implemented for angular observables."
        )

    G, H = int.GH(
        energy,
        cnf["Q"],
        F,
        E,
        cnf["nuclear_order"],
        cnf["output_mode"],
        radiative=radiative,
        weak_magnetism=cnf["weak_magnetism"],
        gVmu=gVmu,
    )

    return G, H


def main():
    """
    Run the BBKING configuration, electromagnetic, and integration pipeline.

    Returns
    -------
    list
        Four-item list `[cnf, energy, F, E]` containing the resolved
        configuration, electron kinetic-energy grid in MeV, charge-density
        factors, and current-density factors.

    Notes
    -----
    The function loads and validates the input configuration, creates a
    temporary output directory, resolves nuclear and electromagnetic inputs,
    evaluates phase-space factors and the summed-electron spectrum, and
    writes the resolved configuration and results to `output_folder`.
    Temporary files are removed unless debug mode is enabled.
    """
    print("Loading BBKING input configuration...")
    cnf = input.load_config()
    print("Config loaded. Validating...")
    input.validate_config(cnf)
    print("Config loaded and validated successfully. Setting up nuclear input...")
    # The configuration so far looks good, we can now set up the nuclear input, first we make a temporary directory

    output.make_temp_dir()

    # we output the energy to feed to the electrostatic model

    energy: np.ndarray = setup_nuclear(cnf)
    print("Finished setting up nuclear input. Setting up electromagnetic model...")
    F, E, radiative, gVmu = setup_electromagnetic(cnf, energy)
    print("Finished setting up electromagnetic model. Setting up integrand...")
    G, H = setup_integrand(
        cnf,
        energy,
        F,
        E,
        radiative,
        gVmu,
    )
    Tee = energy
    dGamma_dTee = int.spectrum_Tee(
        Tee / cnf["Q"],
        cnf["gA"],
        cnf["MGT1"],
        cnf["Q"],
        energy,
        F,
        xi31=cnf.get("xi31", 0.0),
        xi51=cnf.get("xi51", 0.0),
        E=E,
        radiative=radiative,
        gVmu=gVmu,
        delta0=cnf["delta0"],
        delta2=cnf["delta2"],
        kappa_wm=cnf["kappa_wm"],
    )

    print("Finished setting up integrand. Computing observables...")
    plots.save_config(cnf)

    plots.save_scalars(cnf, G, H)
    plots.save_spectrum(cnf, Tee, dGamma_dTee)
    # plots.plot_spectrum(cnf, Tee, dGamma_dTee, G, normalise=True)

    # cleaning up temporary folder o
    # if Path(const.out_dir).is_dir(): shutil.rmtree(const.out_dir)

    if cnf["debug"] is not True:
        output.remove_temp_dir()
    print("BBKING has completed successfully.\n")

    return [cnf, energy, F, E]


if __name__ == "__main__":
    main()
