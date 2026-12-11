"""Coordinate configuration, model setup, phase-space integration, and output."""

from collections.abc import Callable
from pathlib import Path

import numpy as np

import helpers.electromagnetics.atomic_exchange as at_exchange
import helpers.electromagnetics.electrostatic_analytical as es_analytical
import helpers.electromagnetics.electrostatic_numerical as es_numerical
import helpers.electromagnetics.radiative_corrections as rad
import helpers.integrand as int
import helpers.io.input as input
import helpers.io.output as output
import helpers.nuclear.nuclear_chiral as chiral
import helpers.nuclear.nuclear_models as nmodel
import helpers.nuclear.nuclear_radius as nuc_rad


def setup_nuclear(cnf: dict) -> np.ndarray:
    """Resolve nuclear inputs and create the requested summed-energy grid.

    Parameters
    ----------
    cnf : dict
        Validated configuration. Updated with the resolved radius, nuclear
        model parameters, and correction metadata.

    Returns
    -------
    numpy.ndarray
        Summed-electron kinetic-energy grid in MeV, written to the temporary
        output directory by :func:`output.create_energy_list`.

    Raises
    ------
    ValueError
        If the radius specification is unsupported or the resolved ``gA``,
        ``Q``, or ``MGT1`` lies outside the setup sanity-check range.
    TypeError
        If the nuclear-model name cannot be used as a module attribute.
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

    if cnf["nuclear_model"] == "custom_nme":
        nme = nmodel.custom_nme(
            cnf["proton_number"],
            cnf["nucleon_number"],
            cnf["interaction"],
            cnf["nuclear_order"],
            MGT1=cnf["MGT1"],
            xi31=cnf.get("xi31"),
            xi51=cnf.get("xi51"),
        )
    else:
        nme = getattr(nmodel, cnf["nuclear_model"])(
            cnf["proton_number"],
            cnf["nucleon_number"],
            cnf["interaction"],
            cnf["nuclear_order"],
        )

    cnf.update(nme)

    # we perform a last second nuclear sanity check that the values are reasonable

    if not (2 > cnf["gA"] > 0.1):
        raise ValueError(f"invalid gA: {cnf['gA']}, must be between 0.1 and 2")
    if not (5 > cnf["Q"] > 0.1):
        raise ValueError(f"invalid Q: {cnf['Q']}, must be between 0.1 and 5")
    if not (10 > cnf["MGT1"] > 0.01):
        raise ValueError(f"invalid MGT1: {cnf['MGT1']}, must be between 0.01 and 10")

    # the summed electron kinetic energy integration domain, generates energy_list.csv
    energy = output.create_energy_list(cnf["custom_input"], cnf["Q"], cnf["energy_bin_width"])

    # chiral corrections, are set to 1 (no effect) if disabled, otherwise the chiral and weak-magnetism shifts are calculated and stored in the configuration
    cnf["kappa_wm"] = chiral.weak_magnetism_kappa(cnf)
    if cnf["pion_exchange"] or cnf["weak_magnetism"] or cnf["double_fermi"]:
        if cnf["nuclear_model"] != "custom_nme":
            cnf["delta0"], cnf["delta2"] = chiral.chiral_corr(cnf)
        else:
            missing = [
                key
                for key, order in (("delta0", 0), ("delta2", 2))
                if cnf["nuclear_order"] >= order and cnf.get(key) is None
            ]
            if missing:
                raise ValueError(
                    f"{', '.join(missing)} must be provided when using "
                    "custom_nme with chiral corrections enabled."
                )
    
    return energy


def setup_electromagnetic(
    cnf: dict,
    energy: np.ndarray,
) -> tuple[
        np.ndarray,
        np.ndarray,
        Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray] | None,
        Callable[[np.ndarray, np.ndarray], np.ndarray] | None]:

    """Calculate electron factors and prepare the optional correction callbacks.

    Parameters
    ----------
    cnf : dict
        Validated configuration. The daughter-charge argument ``Zd`` is set
        in place.
    energy : numpy.ndarray
        Electron kinetic-energy grid in MeV on which to calculate the factors.

    Returns
    -------
    tuple
        ``(F, E, radiative, exchange)``. ``F`` and ``E`` are dimensionless
        charge- and current-density factors on ``energy``. ``radiative`` is
        a callable accepting total electron energies and the electron
        opening-angle cosine, or ``None`` when radiative corrections are
        disabled. ``exchange`` is a callable accepting the two electron
        kinetic energies and returning the combined atomic-exchange
        factor ``(1 + eta(T1)) * (1 + eta(T2))``, or ``None`` when exchange
        is disabled.

    Raises
    ------
    ValueError
        If the selected electrostatic model has no setup implementation, or
        if ``exchange`` is evaluated outside its tabulated energy range.

    Raises
    ------
    ValueError
        If the selected electrostatic model has no setup implementation.

    Notes
    -----
    Implemented electrostatic choices are ``none``, ``analytical_fermi``,
    ``radial_fermi``, ``finite_size_tf_fermi``, and ``custom_potential``.
    The factors are saved through :func:`output.save_fne`. The validator
    currently accepts ``custom_fermi``, but this setup routine does not
    implement that option.
    """

    # the daughter charge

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
    elif cnf["electrostatic_model"] in {
        "radial_fermi",
        "finite_size_tf_fermi",
    }:
        F, E = es_numerical.num_pot(
            T=energy,
            rN=cnf["rN"],
            kappa=cnf["kappa"],
            Z=cnf["Zd"],
            model=cnf["electrostatic_model"],
            custom_potential=None,
            customcsv_mesh=None,
        )
    elif cnf["electrostatic_model"] == "DHFS":
        potential_path, customcsv_path = es_numerical.dhfs_pot(cnf)
        F, E = es_numerical.num_pot(
            T=energy,
            rN=cnf["rN"],
            kappa=cnf["kappa"],
            Z=cnf["Zd"],
            model="DHFS",
            custom_potential=potential_path,
            customcsv_mesh=customcsv_path,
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

        def _radcorr(Ee1, Ee2, y12):
            return rad.radiative_correction(Ee1, Ee2, y12, Q=cnf["Q"], mu=cnf["mu"])

        radiative = _radcorr
    else:
        radiative = None

    if cnf["exchange_correction"]:
        exchange_factor = at_exchange.exchange_interpolator(cnf) 

        def _exchange(kinetic_1, kinetic_2):
            return exchange_factor(kinetic_1) * exchange_factor(kinetic_2)

        exchange = _exchange
    else:
        exchange = None
        
    return F, E, radiative, exchange


def setup_integrand(
    cnf: dict,
    energy: np.ndarray,
    F: np.ndarray,
    E: np.ndarray,
    radiative: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray] | None,
    exchange: Callable[[np.ndarray, np.ndarray], np.ndarray] | None,
) -> tuple[dict[str, float], dict[str, float]]:
    """Calculate the requested G and, when needed, H phase-space factors.

    Parameters
    ----------
    cnf : dict
        Configuration containing the Q value, nuclear expansion order,
        output modes, and correction flags.
    energy : numpy.ndarray
        Electron kinetic-energy grid in MeV.
    F : numpy.ndarray
        Charge-density electron factors on ``energy``.
    E : numpy.ndarray
        Current-density electron factors on ``energy``.
    radiative : callable or None
        Optional correction callback with signature
        ``radiative(Ee1, Ee2, y12)``; ``Ee1`` and ``Ee2`` are total energies.
    exchange : callable or None
        Optional atomic-exchange factor with signature
        ``exchange(T1, T2)``; ``T1`` and ``T2`` are kinetic energies in MeV.
        
    Returns
    -------
    tuple[dict[str, float], dict[str, float]]
        ``(G, H)``. ``G`` contains the requested energy-spectrum factors;
        ``H`` is empty unless an angular observable was requested.

    Raises
    ------
    NotImplementedError
        If radiative corrections are requested with an angular observable, or
        if chiral/weak-magnetism corrections are requested with an angular
        observable.
    """
    modes = {cnf["output_mode"]} if isinstance(cnf["output_mode"], str) else set(cnf["output_mode"])
    if (cnf["pion_exchange"] or cnf["weak_magnetism"]) and (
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
        exchange=exchange,
        kappa_wm=cnf["kappa_wm"],
    )

    return G, H


def main():
    """Run the configured BBKING calculation and write its output files.

    Returns
    -------
    list
        ``[cnf, energy, F, E]``: the resolved configuration, electron-factor
        interpolation grid in MeV, and the charge- and current-density
        factors on that grid.

    Notes
    -----
    The pipeline loads and validates the configuration, creates temporary
    files, resolves nuclear and electromagnetic inputs, calculates G/H and
    the summed-electron spectrum, and writes the resolved configuration,
    scalar observables, and spectrum under ``output_folder``. Temporary data
    are removed unless ``debug`` is true.
    """
    print("Loading BBKING input configuration...")
    cnf = input.load_config()
    print("Config loaded. Validating...")
    input.validate_config(cnf)
    print("Config loaded and validated successfully. Setting up nuclear input...")
    # The configuration so far looks good, we can now set up the nuclear input, first we make a temporary directory

    output.make_temp_dir()

    # we output the energy to feed to the electrostatic model

    Tee: np.ndarray = setup_nuclear(cnf)
    energy: np.ndarray = int.electron_factor_grid(Tee, cnf["Q"])
    print("Finished setting up nuclear input. Setting up electromagnetic model...")
    F, E, radiative, exchange = setup_electromagnetic(cnf, energy)
    print("Finished setting up electromagnetic model. Setting up integrand...")
    modes = set(cnf["output_mode"])
    need_scalars = bool(modes & {"T1/2", "Gamma", "PSFs", "ang_cor"})
    need_G = bool(
        need_scalars
        or modes & {"dGamma/dTee_normalised", "dG/dTee_normalised"}
    )
    G: dict[str, float] = {}
    H: dict[str, float] = {}
    if need_G:
        G, H = setup_integrand(
            cnf,
            energy,
            F,
            E,
            radiative,
            exchange,
        )

    dG_spectra = None
    if modes & {"dG/dTee", "dG/dTee_normalised"}:
        dG_spectra = int.spectrum_G_Tee(
            Tee / cnf["Q"],
            cnf["Q"],
            energy,
            F,
            cnf["nuclear_order"],
            xi31=cnf.get("xi31", 0.0),
            xi51=cnf.get("xi51", 0.0),
            E=E,
            radiative=radiative,
            exchange=exchange,
            delta0=cnf["delta0"],
            delta2=cnf["delta2"],
            kappa_wm=cnf["kappa_wm"],
            weak_magnetism=cnf["weak_magnetism"],
        )

    need_rate_spectrum = bool(
        modes & {"dGamma/dTee", "dGamma/dTee_normalised"}
    )
    dGamma_dTee: np.ndarray | None = None
    if need_rate_spectrum:
        if dG_spectra is not None:
            dGamma_dTee = (
                np.log(2.0)
                * cnf["gA"] ** 4
                * cnf["MGT1"] ** 2
                * dG_spectra["total"]
            )
        else:
            dGamma_dTee = int.spectrum_Tee(
                Tee / cnf["Q"],
                cnf["gA"],
                cnf["MGT1"],
                cnf["Q"],
                energy,
                F,
                cnf["nuclear_order"],
                xi31=cnf.get("xi31", 0.0),
                xi51=cnf.get("xi51", 0.0),
                E=E,
                radiative=radiative,
                exchange=exchange,
                delta0=cnf["delta0"],
                delta2=cnf["delta2"],
                kappa_wm=cnf["kappa_wm"],
            )

    print("Finished setting up integrand. Computing observables...")

    output.save_config(cnf)

    if need_scalars:
        output.save_scalars(cnf, G, H)
    if dG_spectra is not None:
        output.save_G_spectrum(cnf, Tee, dG_spectra, G=G)
    if dGamma_dTee is not None:
        output.save_spectrum(cnf, Tee, dGamma_dTee, G=G)

    # cleaning up temporary folder o
    # if Path(const.out_dir).is_dir(): shutil.rmtree(const.out_dir)

    if cnf["debug"] is not True:
        output.remove_temp_dir()
    print("BBKING has completed successfully.\n")

    if "T1/2" in modes:
        print(
            int.half_life(
                int.decay_rate(
                    G,
                    gA=cnf["gA"],
                    MGT=cnf["MGT1"],
                    xi31=cnf["xi31"],
                    xi51=cnf["xi51"],
                    delta0=cnf["delta0"],
                    delta2=cnf["delta2"],
                    kappa_wm=cnf["kappa_wm"],
                )
            )
        )


if __name__ == "__main__":
    main()
