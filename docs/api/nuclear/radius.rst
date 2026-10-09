Nuclear radius
===============

**Module:** ``helpers.nuclear.nuclear_radius``

.. module:: helpers.nuclear.nuclear_radius
  :no-index:
.. currentmodule:: helpers.nuclear.nuclear_radius

This module resolves the nuclear radius :math:`r_N` from the ``rN``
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
     - :func:`empirical_rn` computes
       :math:`r_N = 1.2\,A^{1/3}\ \text{fm}`.
   * - ``"measured"``
     - :func:`measured_rn` returns the tabulated root-mean-square charge
       radius from Angeli :cite:`angeli2013table` for supported isotopes.
       Supported isotopes: :math:`^{48}`\ Ca, :math:`^{76}`\ Ge,
       :math:`^{82}`\ Se, :math:`^{96}`\ Zr, :math:`^{100}`\ Mo,
       :math:`^{116}`\ Cd, :math:`^{130}`\ Te, :math:`^{136}`\ Xe.

All values are stored and passed internally in :math:`\text{MeV}^{-1}`.
The conversion uses :math:`1\ \text{fm} = 1/\texttt{fmMeV}\ \text{MeV}^{-1}`.

.. rubric:: Functions

.. automodule:: helpers.nuclear.nuclear_radius
   :members:
   :member-order: bysource
