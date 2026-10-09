RADIAL interface
================

**Module:** ``helpers.electromagnetics.radial``

.. module:: helpers.electromagnetics.radial
   :no-index:
.. currentmodule:: helpers.electromagnetics.radial

This module provides the Python interface to the RADIAL Fortran package
:cite:`salvat1995accurate`, which solves the Dirac equation numerically
for a user-supplied electrostatic potential and returns radial electron
wavefunctions.

RADIAL operates in atomic units internally. :func:`fortran_input` converts
the BBKING potential grid (in MeV and fm) to atomic units before writing
the RADIAL input files. Results are converted back to natural units by
:func:`~helpers.electromagnetics.electrostatic_numerical.num_pot` before
being returned to the integration module.

The numerical pipeline proceeds as follows:

1. :func:`fortran_input` converts the CSV potential and optional mesh to
   RADIAL-readable plain-text files.
2. :func:`make_job_batches` creates four NUMPOTEN batch input files: two
   for the Coulomb potential (:math:`\kappa` and :math:`-\kappa`) and two
   for the free potential, used to form the ratio :math:`F = \rho_{\rm on} / \rho_{\rm off}`.
3. :func:`run_numpoten` executes the RADIAL NUMPOTEN binary for each batch
   file and writes radial wavefunction files to the temporary directory.
4. :func:`compute_fermi_function` reads the wavefunction output files,
   interpolates the large and small radial components :math:`P` and
   :math:`Q` to the nuclear radius :math:`r_N`, and constructs

   .. math::

      F = \frac{P_{\rm cm}^2 + Q_{\rm cp}^2}{P_{\rm fm}^2 + Q_{\rm fp}^2}, \qquad
      E = \frac{2\,P_{\rm cm}\,Q_{\rm cp}}{P_{\rm fm}^2 + Q_{\rm fp}^2}.

.. rubric:: Functions

.. automodule:: helpers.electromagnetics.radial
   :members:
   :member-order: bysource
