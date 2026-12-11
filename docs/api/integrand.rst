Integrand module
================

**Module:** ``helpers.integrand``

.. module:: helpers.integrand
  :no-index:
  
.. currentmodule:: helpers.integrand

The integrand module calculates two-neutrino double-beta-decay phase-space
factors, differential decay rates, electron energy spectra, and
angular-correlation observables. It combines the electron electromagnetic
factors with the kinematic phase space and the nuclear-expansion coefficients
of the Šimković formalism :cite:`vsimkovic2018improved`.

Phase-space factors
-------------------

The :func:`GH` function calculates the G and H phase-space factors. G factors
enter the energy-spectrum observables; H factors enter the
angular-correlation observables. Both are labelled by their
nuclear-expansion index:

- **G** factors: :math:`G_0,\ G_2,\ G_{22},\ G_4`
- **H** factors: :math:`H_0,\ H_2,\ H_{22},\ H_4`

The ``nuclear_order`` configuration value determines which labels are
computed:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - ``nuclear_order``
     - Computed labels
   * - ``0``
     - ``"0"``
   * - ``1``
     - ``"0"``, ``"2"``
   * - ``2``
     - ``"0"``, ``"2"``, ``"22"``, ``"4"``

Electromagnetic factors
-----------------------

The phase-space integrals require two energy-dependent electron factors
supplied by the electromagnetic module:

.. list-table::
   :header-rows: 1
   :widths: 10 90

   * - Factor
     - Description
   * - :math:`F`
     - Fermi function, Charge density. Enters G factors and all
       energy-spectrum observables.
   * - :math:`E`
     - Fermi function, Current density. Enters H factors and
       angular-correlation observables.

Both factors are evaluated on the kinetic-electron-energy grid and
interpolated with bounded cubic splines during integration.

Kinematic coordinates
---------------------

The differential rate is evaluated in normalised energy coordinates.
Let :math:`Q` be the decay Q value and :math:`T_{e_1}`, :math:`T_{e_2}` the
individual electron kinetic energies. Define the **summed** and
**asymmetry** coordinates

.. math::

   \hat{T}_s = \frac{T_{e_1} + T_{e_2}}{Q}, \qquad
   \hat{T}_d = \frac{T_{e_1} - T_{e_2}}{T_{e_1} + T_{e_2}},

so that both variables range over :math:`[0, 1]` within the physical
region, mapping the integration to the unit square. Exploiting the
:math:`e_1 \leftrightarrow e_2` symmetry, the :math:`\hat{T}_d` integral
runs from 0 to 1. The opening-angle coordinate is

.. math::

   y_{12} = \cos\theta_{12} \in [-1, 1].

Units
-----

All energies, masses, and rates inside BBKING use natural units with
:math:`\hbar = c = 1` and MeV as the base energy unit. The one exception
is the RADIAL package, which uses atomic units internally; the RADIAL
interface module handles the conversion. The :func:`half_life` function
converts the decay rate to years using the reduced Planck constant and the
seconds-to-years factor.

Integrated observables
----------------------

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Function
     - Description
   * - :func:`GH`
     - Computes G and H phase-space factors at the requested nuclear order.
   * - :func:`K_total`
     - Computes the integrated electron angular-correlation coefficient.
   * - :func:`decay_rate`
     - Computes the total two-neutrino decay rate in natural MeV units.
   * - :func:`half_life`
     - Converts a decay rate to a half-life in years.

Differential observables
------------------------

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Function
     - Description
   * - :func:`dGamma`
     - Differential decay rate as a function of
       :math:`\hat{T}_s`, :math:`\hat{T}_d`, and :math:`y_{12}`.
   * - :func:`kappa`
     - Differential electron angular-correlation coefficient.
   * - :func:`spectrum_Tee`
     - Summed-electron kinetic-energy spectrum :math:`d\Gamma/dT_s`.
   * - :func:`spectrum_Tdiff`
     - Reserved interface for the asymmetry spectrum
       :math:`d\Gamma/dT_d`. Not yet implemented.

Functions
---------

.. automodule:: helpers.integrand
   :members:
   :member-order: bysource
