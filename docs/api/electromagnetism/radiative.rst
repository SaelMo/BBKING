Radiative corrections
=====================

**Module:** ``helpers.electromagnetics.radiative_corrections``

.. module:: helpers.electromagnetics.radiative_corrections
   :no-index:
.. currentmodule:: helpers.electromagnetics.radiative_corrections

This module implements the leading-order :math:`\mathcal{O}(\alpha)`
radiative correction to the two-neutrino double-beta decay rate, following
de Vries et al. :cite:`de2026radiative`.

The main interface is :func:`radiative_correction`. It returns the
implemented combination of the running vector coupling and the Sirlin
kinematic function:

.. math::

   g_V(\mu)^4
   + \frac{\alpha_{\mathrm{RG}}(\mu)}{2\pi}
     g_{\mathrm{Sirlin}}(E_{e_1}, E_{e_2}, y_{12}; Q, \mu).

Here, :func:`gV_running` evaluates the vector coupling at the requested
scale, and :func:`alpha_RG` evaluates the running fine-structure constant.
If ``mu=False``, :func:`radiative_correction` uses the scale
:math:`2(Q + 2m_e)`. Otherwise, ``mu`` specifies the renormalization
scale in MeV.

Sirlin function
---------------

The primary inputs to the Sirlin functions are the two electron energies
and the angle between the electrons.

The angular dependence arises from the electron-electron Coulomb
repulsion and interference between real-emission contributions from the
two electrons.

The only nuclear dependence enters through the Q value. However, there
is also a dependence on the 't Hooft parameter.

Running couplings
-----------------

:func:`alpha_RG` evaluates the one-loop running of the fine-structure
constant, including the electron, muon, and tau mass thresholds.

The vector coupling :func:`gV_running` also runs with the energy scale.
Its running is included in the radiative corrections to account for
virtual contributions, charge running, and nuclear coupling running.

Supporting functions
--------------------

- :func:`Li2`: evaluates the dilogarithm using SciPy's Spence function.
- :func:`K`: evaluates the auxiliary logarithm-and-dilogarithm function
  used by :func:`Ieps`.
- :func:`Ieps`: evaluates the special function originating from the
  interference between real emission from electrons one and two in
  dimensional regularization.
- :func:`gSirlin`: evaluates the Sirlin kinematic function for the two
  emitted electrons.
- :func:`lepton_species_count`: counts the charged-lepton mass thresholds
  below the specified scale.
- :func:`alpha_RG`: evaluates the running fine-structure constant.
- :func:`gamma_of_alphamu`: evaluates the implemented anomalous-dimension
  expression.
- :func:`gV_running`: runs the vector coupling to the requested scale.
- :func:`radiative_correction`: combines the running-coupling and Sirlin
  terms.