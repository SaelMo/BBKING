Nuclear radius
===============

**Module:** ``helpers.nuclear.nuclear_radius``

.. module:: helpers.nuclear.nuclear_radius
   :no-index:
.. currentmodule:: helpers.nuclear.nuclear_radius

This module provides empirical and tabulated nuclear charge radii in
:math:`\text{MeV}^{-1}`. The radius mode is selected through the ``rN``
configuration field. Three modes are supported, corresponding to the
allowed values documented in :ref:`configuration`:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - ``rN`` value
     - Description
   * - Numeric value
     - Used directly, in :math:`\text{MeV}^{-1}`.
   * - ``"empirical"``
     - Uses :func:`empirical_rn` to calculate
       :math:`r_N = 1.2\,A^{1/3}\ \text{fm}` and convert it to
       :math:`\text{MeV}^{-1}`.
   * - ``"measured"``
     - Uses :func:`measured_rn` to return a tabulated root-mean-square
       charge radius from Angeli :cite:`angeli2013table`, converted to
       :math:`\text{MeV}^{-1}`.

The measured-radius table currently supports :math:`^{48}\mathrm{Ca}`,
:math:`^{76}\mathrm{Ge}`, :math:`^{82}\mathrm{Se}`, :math:`^{96}\mathrm{Zr}`,
:math:`^{100}\mathrm{Mo}`, :math:`^{116}\mathrm{Cd}`,
:math:`^{130}\mathrm{Te}`, and :math:`^{136}\mathrm{Xe}`. Unsupported
isotopes raise ``ValueError`` when ``"measured"`` is selected.

All radii returned by the functions are in :math:`\text{MeV}^{-1}`.

Supporting functions
--------------------

- :func:`empirical_rn`: calculates the empirical radius from the mass
  number ``A`` and returns it in :math:`\text{MeV}^{-1}`.
- :func:`measured_rn`: returns the tabulated root-mean-square charge radius
  for the isotope specified by ``Z`` and ``A``, in
  :math:`\text{MeV}^{-1}`.
