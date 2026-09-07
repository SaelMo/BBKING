
import numpy as np

import helpers.electromagnetics.electrostatic_analytical as es_analytical
import helpers.electromagnetics.electrostatic_numerical as es_numerical
import helpers.integrand as int
import helpers.io.input as input
import helpers.io.output as output
import helpers.nuclear.nuclear_models as nmodel
import helpers.nuclear.nuclear_radius as nuc_rad


def setup_nuclear(cnf: dict) -> np.ndarray:
    """
    Goal:
        Setup nuclear inputs based on requested model.
    Input:
        cnf (dict)->parsed and validated config dict
    Output:
        energy (np.ndarray)->array of energies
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
    energy = output.create_energy_list(
        cnf["custom_input"], cnf["Q"], cnf["energy_bin_width"]
    )

    # we perform a last second nuclear sanity check that the values are reasonable
    if not (2 > cnf["gA"] > 0.1):
        raise ValueError(f"invalid gA: {cnf['gA']}, must be between 0.1 and 2")
    if not (5 > cnf["Q"] > 0.01):
        raise ValueError(f"invalid Q: {cnf['Q']}, must be between 0.1 and 5")
    if not (10 > cnf["MGT1"] > 0.01):
        raise ValueError(f"invalid MGT1: {cnf['MGT1']}, must be between 0.01 and 10")
    
    ########## add Fermi/pion/weak correction inputs here ##########
    return energy


def setup_electromagnetic(
    cnf: dict, energy: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """
    Goal:
        Setup electromagnetic model based on requested model.
    Input:
        cnf (dict)->parsed and validated config dict
        energy (np.ndarray)->array of energies
    Output:
        F (np.ndarray)-> Charge Density Fermi Function
        E (np.ndarray)-> Current Density Fermi Function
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

    # models involving the evaluation of analytical models
    elif cnf["electrostatic_model"] == "standard_fermi":
        if cnf["interaction"] in ["2nbb", "0nbb", "0nbbMAJ"]:
            F, E = es_analytical.standard_fermi(
                energy, cnf["rN"], cnf["kappa"], cnf["Zd"], cnf["hard_radcorr"]
            )
        elif cnf["interaction"] in ["ECEC"]:
            # to do, add function for bound
            pass
        elif cnf["interaction"] in ["ECb+"]:
            # to do, add function for bound and also turn function into triple argument function for bound and free
            pass
        else:
            raise ValueError(
                f"invalid interaction: {cnf['interaction']} for standard_fermi model"
            )

    elif cnf["electrostatic_model"] == "analytical_fermi":
        # merge analytical fermi function into standard fermi function, and turn on abscontion of p r approximation as correction
        F, E = es_analytical.f_e_analytic(energy, cnf["rN"], cnf["kappa"], cnf["Zd"])

    # models involving numerical potentials
    elif cnf["electrostatic_model"] in (
        "radial_fermi",
        "finite_size_tf_fermi",
        "custom_potential",
    ):
        F, E = es_numerical.num_pot(
            energy,
            cnf["rN"],
            cnf["kappa"],
            cnf["daughter_charge"],
            cnf["electrostatic_model"],
            cnf["custom_pot"],
            cnf["custom_mesh"],
        )
        # add bound states, analytically already tested to overlap
    else:
        raise ValueError(f"invalid electrostatic_model: {cnf['electrostatic_model']}")

    output.save_fne(energy, F, E)

    ########## add radiative corrections here, note that mu may differ between electrostatic and radiative ##########

    # Fermi functions may be artifically divergent at low energy, need to check before exporting
    return F, E


def setup_integrand(
    cnf: dict, energy: np.ndarray, F: np.ndarray, E: np.ndarray
) -> None:
    """
    Goal:
        Setup integrand based on requested model.
    Input:
        cnf (dict)->parsed and validated config dict
        energy (np.ndarray)->array of energies
        F (np.ndarray)->electromagnetic form factor
        E (np.ndarray)->electromagnetic potential
    Output:
        None
    """

    # we first compute the phase space factors G_i as they are always necessary
    # if we do not just integrate out the angular term, we need to calculate H as well

    # Calculate the phase space factors
    GH = int.GH(energy, cnf["Q"], F, E, cnf["nuclear_order"], cnf["output_mode"])
    print(GH)
    return GH

def main():
    print("Loading BBKING input configuration...")
    cnf = input.load_config()
    print("Config loaded. Validating...")
    input.validate_config(cnf)
    print("Config loaded and validated successfully. Setting up nuclear input...")
    # The configuration so far looks good, we can now set up the nuclear input, first we make a temporary directory
    output.make_temp_dir()

    # we output the energy to feed to the electrostatic model
    energy: np.ndarray = setup_nuclear(cnf)
    print(cnf)
    print("Finished setting up nuclear input. Setting up electromagnetic model...")
    F, E = setup_electromagnetic(cnf, energy)
    print("Finished setting up electromagnetic model. Setting up integrand...")
    print(F, E)
    setup_integrand(cnf, energy, F, E)

    # print("Finished setting up integrand. Computing observables...")

    # plotter.make_all_plots(cnf)

    # cleaning up temporary folder o
    # if Path(const.out_dir).is_dir(): shutil.rmtree(const.out_dir)

    if cnf["debug"] is not True:
        output.remove_temp_dir()
    # print("BBKING has completed successfully.")
    return [cnf, energy, F, E]


if __name__ == "__main__":
    main()
