Analytical Fermi functions
=======================================================================

**Module:** ``helpers.electromagnetics.electrostatic_analytical``

This module implements analytical point-Coulomb electron factors for
two-neutrino double-beta decay. All routines evaluate the Dirac-Coulomb
scattering wavefunctions at the nuclear radius and construct the
charge-density factor :math:`F` and current-density factor :math:`E`
that enter the phase-space integrals.

Two levels of approximation are available, selected via the ``full_pr``
flag of :func:`analytical_fermi`:

- **Long-wavelength approximation** (``full_pr=False``): retains only the
  leading-order term in :math:`p r_N \to 0`. The current-density factor
  is constructed as :math:`E = F \cdot p / E_e`.
- **Full point-Coulomb** (``full_pr=True``): retains the finite
  :math:`p r_N` dependence of the Dirac-Coulomb radial functions. The
  factors are constructed from the leading radial components
  :math:`g_{-1}` and :math:`f_{+1}` as
  :math:`F = g_{-1}^2 + f_{+1}^2` and :math:`E = 2\,g_{-1}\,f_{+1}`.

An optional hard ultraviolet radiative correction is applied when
``hard_radcorr=True``. This multiplies both :math:`F` and :math:`E` by
the finite-size correction factor

.. math::

   \delta_{\mathrm{hard}} = \frac{4S}{(1+S)^2},

where :math:`S = \sqrt{1 - (\alpha Z)^2}` is the relativistic Coulomb
parameter.

The following auxiliary functions support the main interface:

- :func:`hyp1f1_approx` evaluates the confluent hypergeometric function
  :math:`{}_1F_1` via its power-series expansion and is used wherever a
  Dirac-Coulomb wavefunction is required.
- :func:`dirac_coulomb_bound_wavefunctions` returns the large and small
  radial components of the hydrogenic bound-state solution and its
  energy.
- :func:`dirac_coulomb_scattering_wavefunctions` returns the large and
  small radial components of the Dirac-Coulomb scattering solution for
  an outgoing electron.
- :func:`f_e_analytic` computes :math:`F` and :math:`E` by evaluating
  the Coulomb and free scattering wavefunctions at the nuclear radius and
  forming their ratio.

.. currentmodule:: helpers.electromagnetics.electrostatic_analytical

.. rubric:: Functions

.. automodule:: helpers.electromagnetics.electrostatic_analytical
   :members:
   :member-order: bysource