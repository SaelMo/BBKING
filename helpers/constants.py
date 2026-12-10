"""Physical constants, unit conversions, and default paths for BBKING.

Energy-valued constants are in MeV unless stated otherwise. The RADIAL
interface uses atomic units; nuclear radii and coordinates in the physics
routines are generally in MeV^-1.

References
----------
Physical-constant inputs are taken from :cite:p:`PDG2026`, unless stated
otherwise.
"""

import os

from numpy import sqrt

#################################################################
# PHYSICAL CONSTANTS
#################################################################
me = 0.51099895069  # electron mass, [MeV], PDG 2026
mmu = 105.6583755  # muon mass, [MeV], PDG 2026
mtau = 1776.93  # tau mass, [MeV], PDG 2026
alpha = 7.2973525643e-3  # fine structure constant, [-], PDG 2026
Gbeta = (
    1.1663785e-11 * 0.97367
)  # Fermi coupling constant including V_ud CKM element, [MeV^-2], PDG 2026 * PDG 2026
Fpi = 130.2 / sqrt(2)  # pion decay constant, PDG 2026 [MeV]
mN = (938.27208943 + 939.56542194) / 2  # nucleon mass, [MeV], PDG 2026
gM = 4.7  # weak-magnetism coupling, [-], was measured at 4.47(87) uncertainty too large to use, Camarasa-Domene et al. (2026)
gV = 1.0  # vector coupling, [-], citation needed

#################################################################
# UNIT CONVERSION FACTORS
#################################################################
fmMeV = 197.3269804  # fmMeV value to turn distance to inverse energy, PDG 2026
hbar = 6.582119569e-22  # hbar in MeV*s, PDG 2026
sectoyr = 1 / (3600 * 24 * 365.25)  # seconds to years conversion factor, Julian year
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
tolE = 1e-5  # Minimum energy in MeV - useful for logarithmic energy grids.
energy_density = 800 # How many points the energy array will have between tolE and the Q value. 
tsteps = 100  # Number of radial evaluation points.
Nmax = 80  #  Maximum number of expansion coefficients.
rsteps = 25000  # Number of radial grid points.
