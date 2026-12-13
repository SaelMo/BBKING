# BBKING

BBKING calculates differential decay rates for nuclear second-order weak processes for use in Monte Carlo simulations, statistical inference, and particle phenomenology. The program supports Beyond-the-Standard-Model (BSM) scenarios and includes higher-order nuclear and electromagnetic corrections such as weak magnetism, pion-exchange effects, and inner bremsstrahlung. The codebase includes a manual describing the physics models using the language of effective field theory, and the code is designed to be modular and extensible for future work.

Beginning users can look at the `examples` and `tests` folder to see example of the code in action.

### Xe-136 example configuration

There is an example configuration file for the two-neutrino double beta decay of Xe-136 in `examples/Xe136_example.json`. The user can run the code with this configuration file using the following command:
```console
python main.py --config examples/Xe136_example.json
```

The pytest suite includes both analytical
point-Coulomb options, the finite-size Thomas-Fermi model, radiative
corrections, chiral corrections, and the double-Fermi term.
It checks the QRPA inputs from Šimković et al. (arXiv:1804.04227), the Xe-136 correction
shifts from el Morabit et al. (arXiv:2412.14160), and the applicable
point-Coulomb equations. Ghinescu and Stoica (arXiv:2601.10247) holds the latest
phase space factors table as of the time of writing and includes further DHFS, 
exchange and phase-shift corrections beyond the Thomas-Fermi model of the atomic cloud.

## Alpha release note
The code is still a work in progress and is chiefly focused on two neutrino double beta decay. The full release will involve more models and processes and future work is centered around improving performance and tighter input/output handling to prevent misapplication. Feedback and PRs are welcomed.

## Input Configuration

BBKING is run by providing a JSON file to the Python script `main.py --config <example.json>`. This file defines:

- The interaction channel to compute e.g. `2nbb`
- Input file paths for some of the functions, such as a numerical potential to give to the Fermi function calculator
- Which nuclear model input should be used for the nuclear matrix elements, Q value, and the axial-vector coupling
- Higher-order corrections such as chiral or radiative corrections
- Which observables or intermediate results should be included in the final output

The program involves a large number of input checks, but it is the responsibility of the user to compare BBKING's output with their own calculations or those in the literature.


## Configuration Options

### Core options

| Parameter | Description | Default | Type | Valid values |
|----------|------------|---------|------|--------------|
| `project_name` | Name of output project folder | `"Json_basename"` | `str` | ` ` |
| `output_folder` | Directory where results are written | required | `Path` | writable filesystem path |
| `output_mode` | List of output observables to compute | `["T1/2", "dGamma/dTee"]` | `list[str]` | `T1/2`, `dG/dTee`, `dGamma/dTee`, `ang_cor` |
| `interaction` | Weak interaction channel | required | `str` | `2nbb` |
| `nuclear_model` | Nuclear structure model used for matrix element computation | required | `str` | `pnQRPA_suhon_2015`, `NSM_menen_2018`, `QRPA_simko_2018` |
| `proton_number` | Number of protons (Z) in the nucleus | required | `int` | 137 > Z > 0 |
| `nucleon_number` | Total number of nucleons (A = Z + N) | required | `int` | 294 > A > 0 |
| `rN` | Nuclear radius model or value (MeV⁻¹ if numeric) | `"empirical"` | `str` or `float` | `"empirical"`, `"measured"`, or r > 0 |
| `nuclear_order` | Order of Šimković expansion | `0` | `int` | `0`, `1`, `2` |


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
| `radiative_correction` | Enable Sirlin-type radiative corrections | `False` | `bool` | Includes both Sirlin function and running coupling |
| `double_fermi` | Include double-Fermi contribution | `False` | `bool` | Requires user input or literatue NMEs |
| `pion_correction` | Include pion-exchange correction | `False` | `bool` | Requires user input or literatue NMEs |
| `weak_magnetism` | Include weak magnetism correction | `False` | `bool` |  |
| `hard_radcorr` | Include hard radiative correction of 4 * S / (1 + S) ** 2 to standard Fermi Function | `False` | `bool` | Only applicable with `electrostatic_model` = `"standard_fermi"` |


### Custom input files

All user-provided input files are grouped under the `custom_input` configuration dictionary.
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

### Radial Wrapper

BBKING optionally uses the **RADIAL** package for solving Dirac wave equations and computing Fermi functions.

This implementation is based on the Fortran code developed by:

- Francesc Salvat & José M. Fernández-Varea  
  *RADIAL: A Fortran subroutine package for the solution of the radial Schrödinger and Dirac wave equations*  
  DOI: https://doi.org/10.1016/j.cpc.2019.02.011  
  Dataset: https://data.mendeley.com/datasets/h6nbws5h6s/1  
  License: CC BY-NC 3.0

To reduce external dependencies and improve flexibility at nuclear scales relevant for ββ decay, BBKING also includes a native implementation for the scattering and bound Dirac wavefunctions so direct comparison can be done.

## Acknowledgements

**Chief contributor**  
Saad el Morabit
Email: morabitelsaad@gmail.com

**Contributors**  
- Alexander Schyns  
- Theophile Govaert  
- Ian T. Huizenga

And of course, the namesake:

```text
 ++#++++++++++###  - .. #.. #-.. - -+      +###++++++++++++++-+-++-
 ++++++++++#+#- ##+#..#-###----------------.  ##+++++++++-+-+#+++++
 +++++-++++##+++ ..-#.##-.------##-+---------. ###+#++++##++#++++++
 -++++##++##-.+-.#+----------...+..------------. ###+#+++++++-+-+++
 ++++#++++#.# -----------...++#+#--#+-+----------. ##+++#+++++#++++
 #++++++++# #.---+----+.-++++#+#.+---+------------. ##+#++++++++++-
 ++++++++#. --+----..--#-++++-.#++-++-+#-----------. #++++++++++#+-
 ++++#+### +-----.+++#+###+--+++-+++-++------------- #+++++#++++++#
 #+++#++# ..#---+-#++#+++++++++++-+-+++++---------#-.+####++-++++#-
 +++#+++# --+.-+###+#++++++++++----+++#------+-++--+-.    ##+#+++++
 +++++++#-.-+#-#-+-++#++++++++++++##- .--.--+--+#+---#-+-.##+++++++
 +++++++## -.#+-----++++++++++####--+-####+-+-+--+-----+#. #+++++++
 ++++++++#.--++++++--+++++++++++++--#+-+   .---+++-------+ #+++++#-
 ++++++++## --+-+--+++#+#+++++++-+--. #-###--+--+----++#-- #+++#+++
 +++++++++## .-+++##+++#++#++++--.-. # #-.----+---+#+----- #+++#+#+
 ++++++++++## .+#+.-. --.+-..-++#+..##+---++###++++-#+--.. #+++++++
 +++++++++++## +-.-###-    . --#+--+--+++++++++++++-----####+++++++
 ++++++++++++##-.++-...###-+#-++#--+++#+#+++++++----+-- #++++++++++
 ++++++++++++++#-.---#.#- ##++-+++--....-+#++++-+------.##+++++++++
 ++++++++++++++# ---....-+++++-+++--.+##-.-++++-+------- #+++++++++
 +++++++++++++++##.#+---+-+++..-####+++.-..#++++++------.+#++++++++
 ++++++++++++++++##-++#+++++#-##+##+  -.++++++++--------- #++++++++
 +++++++++++++++++#---++++++#        ##+-+--+-.----------.-#+++++++
 ++++++++++++++++++#..-++++-+####+####++++#+----+--------- #+++++++
 +++++++++++++++++++## .-+++++++..-####++-...##-+##-------- ######+
 ++++++++++++++++++++##  .--++--+#+++--   ++++--+----------.#+.++++
 +++++++++++++++++++++### .--+-.+-.  .+####++--------------..#--+-+
 +++++++++++++++++++++++##- -----+#######+.....++----------.+## +#-
 +++++++++++++++++++++++++##. .-++-....  ..-+##++---------- #+#+ .#
 +++++++++++++++++++++++++++##+  ..++-++#####++-----+-----..#++##-.
 +++++++++++++++++++++++++++++####  ..+-+++--..--+-------. ##+++#++
 ++++++++++++++++++++++++++++++++####-     ..-+      ..-.##.-#++++#
 +++++++++++++++++++++++++++++++++++#######-+#########+.+..-- #++++
```