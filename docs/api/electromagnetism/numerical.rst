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
and a coarser geometric outer mesh covers larger radii.

The ``"DHFS"`` electrostatic model runs DHFS to generate the daughter
atom's bound-state potential, converts that potential to the format used by
RADIAL, and then uses RADIAL to calculate :math:`F` and :math:`E`.
The neutral-atom input files under ``radial/DHFS/`` must be available. See
:doc:`dhfs` for the DHFS interface and :doc:`radial` for the numerical
Dirac solver.

For ``"custom_potential"``, provide ``custom_input["custom_pot"]`` as a
CSV with one header row followed by columns ``r`` [MeV\ :sup:`-1`] and
dimensionless ``rV(r)``. An optional ``custom_input["custom_mesh"]`` file
uses the same one-header-row convention and contains one radial-coordinate
column [MeV\ :sup:`-1`]. The validator and RADIAL reader both skip the
header. The converted potential and optional mesh are written to the
temporary ``o/`` directory, matching the locations referenced by RADIAL's
batch input files. See :ref:`custom-input-files` for the complete format
and :doc:`radial` for the solver interface.

.. rubric:: Functions

.. automodule:: helpers.electromagnetics.electrostatic_numerical
   :members:
   :member-order: bysource
