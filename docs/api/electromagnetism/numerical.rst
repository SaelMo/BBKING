Numerical Fermi functions
=========================

**Module:** ``helpers.electromagnetics.electrostatic_numerical``

.. module:: helpers.electromagnetics.electrostatic_numerical
   :no-index:
.. currentmodule:: helpers.electromagnetics.electrostatic_numerical

This module evaluates numerical Fermi functions by constructing a radial
electrostatic potential and computing the Dirac electron wavefunctions
using the RADIAL package (see :doc:`radial`). It provides the
:math:`F` and :math:`E` factors for the ``"radial_fermi"``,
``"finite_size_tf_fermi"``, and ``"custom_potential"`` electrostatic
models (see :ref:`electrostatic-models`).

The main interface is :func:`num_pot`. Because RADIAL is computationally
expensive, :func:`num_pot` evaluates :math:`F` and :math:`E` on a coarse
logarithmic energy grid of 80 points and interpolates to the full grid
with a bounded cubic spline.

The ``"finite_size_tf_fermi"`` model uses the Thomas–Fermi screening
function computed by :func:`thomas_fermi` via the Majorana expansion
:cite:`salvat1995accurate`. The potential is constructed on a two-zone
radial mesh: a dense uniform inner mesh resolves the nuclear interior,
and a coarser geometric outer mesh covers the atomic region.

For units and the RADIAL interface, see :ref:`custom-input-files` and
:doc:`radial`.

.. rubric:: Functions

.. automodule:: helpers.electromagnetics.electrostatic_numerical
   :members:
   :member-order: bysource
