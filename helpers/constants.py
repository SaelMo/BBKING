"""Physical constants, unit conversions, and default paths for BBKING.

Energy-valued constants are in MeV unless their inline unit comment says
otherwise. The RADIAL interface uses atomic units; nuclear radii and
coordinates in the BBKING physics routines are generally in MeV^-1.
"""

import os

from numpy import sqrt

citation_dictionary = {
    "PDG 2026": "Particle Data Group (2026), Review of Particle Physics, F. Takahashi et al. (Particle Data Group), Int. J. Mod. Phys. A 41, 2630011 (2026), (Acessed Oct 13, 2026)",
}

#################################################################
# PHYSICAL CONSTANTS
#################################################################
me = 0.51099895069  # Electron mass, [MeV], PDG 2026
mmu = 105.6583755  # Muon mass, [MeV], PDG 2026
mtau = 1776.93  # Tau mass, [MeV], PDG 2026
alpha = 7.2973525643e-3  # Fine structure constant, [-], PDG 2026
Gbeta = (
    1.1663785e-11 * 0.97367
)  # Fermi coupling constant, including V_ud CKM element, [MeV^-2], PDG 2026 * PDG 2026
Fpi = 130.2 / sqrt(2)  # Pion decay constant, PDG 2026 [MeV]
mN = (938.27208943 + 939.56542194) / 2  # Nucleon mass, [MeV], PDG 2026

#################################################################
# UNIT CONVERSION FACTORS
#################################################################
fmMeV = 197.3269804  # Conversion factor from fm to inverse energy (MeV), PDG 2026
hbar = 6.582119569e-22  # hbar in MeV*s, PDG 2026
sectoyr = 1 / (3600 * 24 * 365.25)  # Seconds to years conversion factor, Julian year
Eh = alpha**2 * me * 1e6  # Hartree energy in eV, PDG 2026
a0 = 0.529177210544e-10 * 1e15  # Bohr radius in fm, PDG 2026

#################################################################
# DEFAULT PATHS
#################################################################
base_dir = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.abspath(os.path.join(base_dir, "..", "o"))
RAD_dir = os.path.abspath(os.path.join(base_dir, "..", "radial"))

#################################################################
# DEFAULT ALGORITHM PARAMETERS
#################################################################
tolE = 1e-5  # Tolerance for energy in MeV
tsteps = 100  # Number of radial evaluation points.
Nmax = 80  #  Maximum number of expansion coefficients.
rsteps = 25000  # Number of radial grid points.
