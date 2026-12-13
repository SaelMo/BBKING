# BBKING

BBKING calculates differential decay rates for nuclear second-order weak processes for use in Monte Carlo simulations, statistical inference, and phenomenological studies. The program supports Beyond-the-Standard-Model (BSM) scenarios and includes higher-order nuclear and electroweak corrections such as weak magnetism, pion-exchange effects, and inner bremsstrahlung.

The codebase includes a manual describing the physics models under a single self-consistent framework using the language of effective field theory.

The `examples` folder provides examples for certain processes that have been compared to the literature and found to be consistent.

## Alpha release note
The code is still a work in progress and is chiefly focused on Xe136 to make verification simpler. The full release will involve more isotopes and models that have been tested, with the focus being rigor rather than breadth.

---

## Input Configuration

BBKING is run by providing a JSON file to the Python script `main.py --config <example.json>`. This file defines:

- The interaction channel to compute (e.g. `2nbb`, `0nbb`, `ECEC`)
- Input file paths for some of the functions, such as the numerical potential
- Which nuclear model input should be used for the nuclear matrix elements, Q value, and the axial-vector coupling
- The treatment of electrostatic corrections (Fermi function variants, finite-size effects, etc.)
- Higher-order corrections (chiral and radiative corrections)
- Which observables or intermediate results should be included in the final output

The program involves a large number of input checks, but it is the responsibility of the user to compare BBKING's output with their own calculations or those in the literature.

### Xe-136 literature-validation configuration

Run the all-corrections Xe-136 example from the repository root with:

```console
python main.py --config examples/Xe136_test.json
```

The pytest suite in `tests/test_xe36.py` exercises both analytical
point-Coulomb options, the finite-size Thomas-Fermi model, radiative
corrections, chiral corrections, weak magnetism, and the double-Fermi term.
It checks the QRPA inputs from Šimković et al. (2018), the Xe-136 correction
shifts from el Morabit et al. (arXiv:2412.14160), and the applicable
point-Coulomb equations. Ghinescu and Stoica (arXiv:2601.10247) is the newest
kinematic-factor calculation identified for this benchmark; its DHFS atomic
wavefunctions include exchange and phase-shift effects beyond BBKING's
Thomas-Fermi model, so it is a comparison target rather than an exact
like-for-like equality.

---

## Configuration Options

### Core options

| Parameter | Description | Default | Type | Valid values |
|----------|------------|---------|------|--------------|
| `project_name` | Name of output project folder | `"Json_basename"` | `str` | ` ` |
| `output_folder` | Directory where results are written | required | `Path` | writable filesystem path |
| `output_mode` | List of output observables to compute | `["T1/2", "dGamma/dTee"]` | `list[str]` | `T1/2`, `Gamma`, `dG/dTee`, `dG/dTee_normalised`, `dGamma/dTee`, `dGamma/dTee_normalised`, `ang_cor` |
| `interaction` | Weak interaction channel | required | `str` | `2nbb`, `0nbb`, `2nbbg`, `ECEC`, `ECb+`, `2nb+b+`, `0nbbMAJ1`, `0nbbMAJ2`, `0nbbMAJ3`, `0nbbMAJ5`, `0nbbMAJ7` |
| `nuclear_model` | Nuclear structure model used for matrix element computation | required | `str` | `pnQRPA_suhon_2015`, `NSM_menen_2018`, `QRPA_simko_2018` |
| `proton_number` | Number of protons (Z) in the nucleus | required | `int` | Z > 0 |
| `nucleon_number` | Total number of nucleons (A = Z + N) | required | `int` | A > 0 |
| `rN` | Nuclear radius model or value (MeV⁻¹ if numeric) | `"empirical"` | `str | float` | `"empirical"`, `"measured"`, or R > 0 |
| `nuclear_order` | Order of Šimković expansion | `0` | `int` | `0`, `1`, `2` |

When `dG/dTee` is requested, BBKING writes
`G_spectrum_<project_name>.csv`. It contains the summed phase-space spectrum
and one column for each expansion term active at the configured
`nuclear_order`. When weak magnetism is enabled, it also contains a separate
coefficient-weighted weak-magnetism correction column; this correction is not
listed among the integrated phase-space factors in `scalars_<project_name>.json`.
`dG/dTee_normalised` writes the corresponding unit-area spectrum against
`Tee/Q` to `G_spectrum_<project_name>_normalised.csv`; its component columns
are contributions normalized by the total integrated G factor, so they sum
to the total normalized spectrum with their expansion coefficients.

---

### Electrostatic correction

| Parameter | Description | Default | Type | Valid values |
|----------|------------|---------|------|--------------|
| `electrostatic_model` | Model for Fermi function / Coulomb correction | `"standard_fermi"` | `str` | `standard_fermi`, `analytical_fermi`, `finite_size_tf_fermi`, `custom_potential`, `none` |
| `kappa` | Angular momentum quantum number of outgoing electrons | `-1` | `int` | `-1`, `1`, `2` |
| `energy_bin_width` | Energy (MeV) bin width used for the calculations, number of bins depends on the Q value | `0.1` | `float` | positive numeric values smaller than Q |
---

### Higher-order corrections

| Parameter | Description | Default | Type | Notes |
|----------|------------|---------|------|------|
| `radiative_correction` | Enable Sirlin-type radiative corrections | `False` | `bool` | optional physics correction |
| `double_fermi` | Include double-Fermi contribution | `False` | `bool` | optional |
| `pion_correction` | Include pion-exchange correction | `False` | `bool` | optional |
| `weak_magnetism` | Include weak magnetism correction | `False` | `bool` | optional |
| `hard_radcorr` | Include hard radiative correction of 4 * S / (1 + S) ** 2 to standard Fermi Function | `False` | `bool` | optional |
---

### Custom input files

All user-provided input files are grouped under the `custom_input` configuration dictionary. Each entry maps a parameter name to a file path. These files allow users to override internally generated quantities with custom data.

| Parameter | Description | Default | Type | Notes |
|---|---|---|---|---|
| `custom_pot` | Custom radial potential file containing `(r, rV(r))`, where `r` is the radial coordinate in MeV⁻¹ | `""` | `CSV file` | 2-column numeric CSV; columns correspond to `r` and `rV(r)` |
| `custom_mesh` | Custom radial mesh file containing radial grid points `r` in MeV⁻¹ | `""` | `CSV file` | 1-column numeric CSV containing mesh points |
| `custom_energy` | Custom energy grid used for observable evaluation in MeV | `""` | `CSV file` | 1-column numeric CSV containing positive energy values |

---

## Prerequisites

### Python dependencies

Core dependencies:

- `numpy` (default format)
- `scipy` (used for integration and special functions)
- `matplotlib` (used for plotting and displaying results)

---

## Radial Wrapper

BBKING optionally uses the **RADIAL** package for solving Dirac wave equations and computing Fermi functions.

This implementation is based on the Fortran code developed by:

- Francesc Salvat & José M. Fernández-Varea  
  *RADIAL: A Fortran subroutine package for the solution of the radial Schrödinger and Dirac wave equations*  
  DOI: https://doi.org/10.1016/j.cpc.2019.02.011  
  Dataset: https://data.mendeley.com/datasets/h6nbws5h6s/1  
  License: CC BY-NC 3.0

To reduce external dependencies and improve flexibility at nuclear scales relevant for ββ decay, BBKING also includes a native implementation for the scattering and bound Dirac wavefunctions.

---

## Acknowledgements

**Chief contributor**  
Saad el Morabit — PhD candidate  
Email: selmorab@nikhef.nl  

**Contributors**  
- Alexander Schyns  
- Theophile Govaert  
- Ian T. Huizenga