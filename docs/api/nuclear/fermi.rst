Fermi matrix elements
======================

**Module:** ``helpers.nuclear.nuclear_fermi``

.. module:: helpers.nuclear.nuclear_fermi
   :no-index:
.. currentmodule:: helpers.nuclear.nuclear_fermi

The double-Fermi contribution to two-neutrino double-beta decay arises from
the vector-vector nuclear current. It is suppressed relative to the
Gamow-Teller contribution by isospin symmetry. Following Niţescu et al.
:cite:`nitescu2021angular`, only the leading-order matrix element
:math:`M_{VV}` is retained; higher-order corrections to an already small
contribution are negligible in practice.

.. note::

   The ``double_fermi`` flag is reserved. This module provides the tabulated
   matrix element :math:`M_{VV}` and vector coupling :math:`g_V` for a
   supported isotope set in preparation for its integration into the
   calculation pipeline.

.. rubric:: Functions

.. automodule:: helpers.nuclear.nuclear_fermi
   :members:
   :member-order: bysource
