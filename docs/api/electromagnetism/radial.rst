RADIAL interface
================

**Module:** ``helpers.electromagnetics.radial``

.. module:: helpers.electromagnetics.radial
   :no-index:
.. currentmodule:: helpers.electromagnetics.radial

This module provides the Python interface to the RADIAL Fortran package
:cite:`salvat1995accurate`, which solves either the Dirac or Schrödinger equation numerically.
It takes a radial mesh, a set of energies, and a static potential. It returns the radial wavefunctions
and, when solving for bound states (WIP), the energy eigenvalues. For scattering wavefunctions,
multiple energies are batched to solve for multiple wavefunctions.
This is similar to solving an electromagnetic simulation one frequency at a time.

RADIAL operates in atomic units internally, while BBKING defaults to SI units.
We therefore convert between SI and atomic units at the input and output of the RADIAL interface where appropriate.
For Fermi function calculations, we also solve for the wavefunctions even though analytical expressions are available.
While less efficient, this allows us to cancel some shared numerical errors between the on- and off-potential wavefunctions at relatively little cost.

NUMPOTEN workflow
-----------------

The calculation proceeds as follows:

1. :func:`fortran_input` converts the potential and optional mesh CSV files
   to RADIAL-readable text files in BBKING's temporary ``o/`` directory.
2. :func:`make_job_batches` creates four batch files for the supplied energy
   grid: two using the input potential and two using a zero potential (free wavefunctions). Each
   pair uses :math:`\kappa` and :math:`-\kappa`.
3. :func:`run_numpoten` runs the RADIAL NUMPOTEN executable for each batch
   file and writes the radial wavefunction files to the temporary
   directory.
4. :func:`compute_fermi_function` reads the wavefunction files and
   interpolates the large and small radial components :math:`g` and
   :math:`f` to the requested radius. The radial dependence of the Fermi function is generally fixed, reducing the two functions to one-dimensional functions.

Fermi factors
-------------

The factors are evaluated at :math:`r=r_N`. The supplied-potential and
free-potential solutions are denoted by :math:`\mathrm{c}` and
:math:`\mathrm{f}`, respectively. The free-potential calculation uses a
zero potential. For each energy, the factors are:

.. math::

   F = \left.\frac{g_{\mathrm{c},\kappa}^{2}(T_e,r) + f_{\mathrm{c},-\kappa}^{2}(T_e,r)}{g_{\mathrm{f},\kappa}^{2}(T_e,r) + f_{\mathrm{f},-\kappa}^{2}(T_e,r)}\right|_{r=r_N}, \qquad E = \left.\frac{\left|2\,g_{\mathrm{c},\kappa}(T_e,r) f_{\mathrm{c},-\kappa}(T_e,r)\right|}{\left(g_{\mathrm{f},\kappa}^{2}(T_e,r) + f_{\mathrm{f},-\kappa}^{2}(T_e,r)\right)\sqrt{\beta^2}}\right|_{r=r_N}.

For angular momentum, the common choice is :math:`\kappa=-1`, but there are edge cases where
we are interested in higher-order partial waves.

Custom input files
------------------

The converter skips one header row in both the potential and optional mesh
CSV files. The potential must contain columns :math:`r`
[MeV\ :sup:`-1`] and dimensionless :math:`rV(r)`. The mesh file contains a
single radial-coordinate column :math:`r` [MeV\ :sup:`-1`]. If no existing
mesh file is supplied, RADIAL uses its standard mesh. The original CSV
files remain at their configured paths; only the RADIAL-format intermediate
files are written to ``o/``.

Supporting functions
--------------------

- :func:`fortran_input`: converts the potential and optional mesh files to
  RADIAL input files.
- :func:`write_batch_file`: writes a NUMPOTEN batch file for an energy grid.
- :func:`make_job_batches`: creates the potential-on and free-potential
  batches for both signs of :math:`\kappa`.
- :func:`run_numpoten`: runs NUMPOTEN for the supplied batch files.
- :func:`compute_fermi_function`: reads the generated wavefunctions and
  calculates :math:`F` and :math:`E`.
- :func:`read_continuum_wf`: reads a NUMPOTEN continuum wavefunction file
  and returns its radial coordinate and :math:`g` and :math:`f` components.

.. automodule:: helpers.electromagnetics.radial
   :members:
   :member-order: bysource