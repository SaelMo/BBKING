# sources for constants
import os

from numpy import sqrt

citation_dictionary = {
    "CODATA 2022": "Mohr, P. , Newell, D. , Taylor, B. and Tiesinga, E. (2025),CODATA Recommended Values of the Fundamental Physical Constants: 2022, Reviews of Modern Physics, [online], https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=958143 (Accessed June 6, 2026)",
    "PDG 2024": "Particle Data Group (2024), Review of Particle Physics, https://ccwww.kek.jp/pdg/2024/reviews/rpp2024-rev-vud-vus.pdf (Accessed June 6, 2026)",
}

#################################################################
# PHYSICAL CONSTANTS
#################################################################
me = 0.51099895069  # electron mass, [MeV], CODATA 2022
alpha = 7.2973525643e-3  # fine structure constant, [-], CODATA 2022
Gbeta = (
    1.1663787e-11 * 0.97413
)  # Fermi coupling constant including CKM, [MeV^-2], CODATA 2022 * PDG 2024
Fpi = 130.2 / sqrt(2)  # pion decay constant, PDG 2024 [MeV^-1],
mN = (938.27208816 + 939.56542052) / 2  # nucleon mass, [MeV], PDG 2024

#################################################################
# UNIT CONVERSION FACTORS
#################################################################
fmMeV = 197.3269804  # fmMeV value to turn distance to inverse energy, CODATA 2022
hbar = 6.582119569e-22  # hbar in MeV*s, CODATA 2022
sectoyr = 1 / (3600 * 24 * 365.25)  # seconds to years conversion factor, Julian year
Eh = 27.211386245981  # Hartree energy in eV, CODATA 2022
a0 = 5.29177210544e-11 * 1e15  # Bohr radius in fm, CODATA 2022

#################################################################
# DEFAULT PATHS
#################################################################
base_dir = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.abspath(os.path.join(base_dir, "..", "o"))
RAD_dir = os.path.abspath(os.path.join(base_dir, "..", "radial"))

#################################################################
# DEFAULT ALGORITHM PARAMETERS
#################################################################
tolE = 1e-3  # tolerance for energy in MeV
