Analytical Electrostatics
==========================

**Module:** ``helpers.electromagnetics.electrostatic_analytical``

.. module:: helpers.electromagnetics.electrostatic_analytical
  :no-index:
.. currentmodule:: helpers.electromagnetics.electrostatic_analytical

This module calculates analytical Fermi functions. We support dropping the usual long-wavelength approximation 
using the Dirac-Coulomb wavefunctions, and additionally include an optional hard ultraviolet correction 
from Plestid & Hill's EFT approach :cite:`hill2024field`.

The wavefunctions are normalized w.r.t. RADIAL's conventions and the Fermi function definitions are covered in section 4.2
of the manual.

- **Long-wavelength** (``full_pr=False``): retains only the leading term
  in :math:`p r_N \to 0`. The current-density factor is constructed as
  :math:`E = F`; the integration kernel supplies the electron velocities.

- **Full point-Coulomb** (``full_pr=True``): retains the finite
  :math:`p r_N` dependence of the Dirac-Coulomb radial functions. The
  factors are constructed from the leading radial components
  :math:`g_{-1}` and :math:`f_{+1}` as
  :math:`F = g_{-1}^2 + f_{+1}^2` and :math:`E = 2\,g_{-1}\,f_{+1} E_e/p`.

The interface returns the classical charge-density factor :math:`F` and
the current-density factor :math:`E` which can be later used in 
differential cross-section calculations. Bound-state Fermi functions are WIP.

Approximation choices
---------------------

The ``full_pr`` consists of choosing the traditional analytical approach or the more complete approach using wavefunctions.

- ``full_pr=False``: uses the leading
  :math:`p r \to 0` expression and uses the common :math:`E=F` approximation.
- ``full_pr=True``: no small `p r \to 0` expansion is done and F and E are calculated separately using Dirac-Coulomb wavefunctions.

Hard correction
---------------------------

When ``hard_radcorr=True``, both charge and current density factors are multiplied by:

.. math::

   \delta_{\mathrm{hard}} = \frac{4S}{(1+S)^2},

The correction is derived for :math:`\kappa=-1` originally and for single beta decay, multiplying the current density by the same
amount is an assumption which is relatively limited in how much of an error it can produce: :math:`\delta_{\mathrm{hard}} -1=-(\alpha Z/2)^4`.

Supporting functions
--------------------

- :func:`hyp1f1_approx`: truncated-series approximation to the confluent hypergeometric function
  :math:`{}_1F_1` or Kummer function. The approximation assumes p r < 1 and goes up to a set amount for us to avoid having 
  to call the full hypergeometric function from a package such as mpmath. The series is found to converge rapidly in practice and the point of truncation is chosen to be conservative.
- :func:`dirac_coulomb_bound_wavefunctions`: bound-state radial
  components and energy. Currently WIP.
- :func:`dirac_coulomb_scattering_wavefunctions`: scattering radial
  components.
- :func:`f_e_analytic`: factors :math:`F` and :math:`E` from Coulomb and
  free scattering wavefunctions.
