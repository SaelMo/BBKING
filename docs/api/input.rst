Input module
============

**Module:** ``helpers.io.input``

.. module:: helpers.io.input
  :no-index:
.. currentmodule:: helpers.io.input

BBKING is driven entirely by a single JSON configuration file passed on
the command line. Running a calculation requires no Python scripting —
supply the file, and BBKING handles the rest:

.. code-block:: bash

   python -m bbking --config my_calculation.json

The configuration is loaded by :func:`load_config` and validated by
:func:`validate_config`. Validation checks types, ranges, consistency
between fields, and applies defaults where applicable.

Validation reference
--------------------

.. list-table::
   :header-rows: 1
   :widths: 22 10 8 18 42

   * - Field
     - Type
     - Required
     - Allowed
     - Description
   * - ``output_folder``
     - string
     - ✓
     - Any path
     - Directory where results are written. Created automatically if it does
       not exist.
   * - ``interaction``
     - string
     - ✓
     - ``"2nbb"``
     - Decay interaction channel. Only ``"2nbb"`` is active in this release.
   * - ``proton_number``
     - int
     - ✓
     - :math:`1 \leq Z \leq 136`
     - Proton number :math:`Z` of the parent isotope; the daughter has
       :math:`Z+2`.
   * - ``nucleon_number``
     - int
     - ✓
     - :math:`1 \leq A \leq 294`
     - Mass number :math:`A`, shared by parent and daughter (isobaric
       transition). Upper bound is Oganesson.
   * - ``nuclear_model``
     - string or dict
     - ✓
     - See :doc:`nuclear/models`
     - Nuclear structure model. Accepts a supported model name or a custom
       dictionary with keys ``gA``, ``MGT1``, and ``Q``.
   * - ``electrostatic_model``
     - string
     - ✓
     - See :ref:`electrostatic-models`
     - Selects the treatment of the emitted electron wavefunctions.
   * - ``project_name``
     - string
     - —
     - Any string
     - Label for the run. Defaults to the JSON filename without ``.json``.
   * - ``nuclear_order``
     - int
     - —
     - :math:`\{0, 1, 2\}`
     - Order of the nuclear expansion. Defaults to ``0``.
   * - ``rN``
     - int, float, or string
     - —
     - :math:`r_N \geq 0`, ``"empirical"``, ``"measured"``
     - Nuclear radius. Defaults to ``"empirical"``. See
       :doc:`nuclear/radius`.
   * - ``kappa``
     - int
     - —
     - :math:`\{-1, 1, 2\}`
     - Dirac angular momentum quantum number :math:`\kappa`. Defaults to
       ``-1``.
   * - ``energy_bin_width``
     - float
     - —
     - :math:`> 0`
     - Bin width of the output energy spectrum in MeV. Defaults to ``0.1``.
   * - ``output_mode``
     - string or list
     - —
     - See :ref:`output-modes`
     - Output quantities to compute. Defaults to
       ``["T1/2", "dGamma/dTee"]``.
   * - ``renormalisation_scale``
     - float or ``false``
     - —
     - :math:`1 \leq \mu \leq 10^3\ \text{MeV}`
     - Renormalisation scale :math:`\mu` for the radiative correction.
       Only valid when ``radiative_correction`` is ``true``. Defaults to
       ``false``.
   * - ``debug``
     - bool
     - —
     - ``true``, ``false``
     - Enables debug output. Defaults to ``false``.

.. _electrostatic-models:

Electrostatic models
--------------------

The ``electrostatic_model`` field selects the treatment of the emitted
electron wavefunctions used to compute :math:`F` and :math:`E`. See
:doc:`electromagnetism` for the full module documentation.

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Model
     - Description
   * - ``"none"``
     - No electromagnetic corrections; :math:`F = E = 1`.
   * - ``"analytical_fermi"``
     - Analytical Dirac-Coulomb Fermi function via
       :func:`~helpers.electromagnetics.electrostatic_analytical.analytical_fermi`.
   * - ``"radial_fermi"``
     - Numerical Dirac-Coulomb Fermi function solved on a radial mesh
       using RADIAL.
   * - ``"finite_size_tf_fermi"``
     - As ``"radial_fermi"`` with finite-size and Thomas–Fermi screening
       corrections.
   * - ``"custom_potential"``
     - Numerical Fermi function for a user-supplied radial potential. See
       ``custom_input["custom_pot"]`` in :ref:`custom-input-files`.
   * - ``"custom_fermi"``
     - User-supplied :math:`(F, E)` table. See
       ``custom_input["custom_fermi"]`` in :ref:`custom-input-files`.

.. _output-modes:

Output modes
------------

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Mode
     - Description
   * - ``"T1/2"``
     - Decay half-life :math:`T_{1/2}`.
   * - ``"dGamma/dTee"``
     - Summed-electron-energy spectrum :math:`d\Gamma/dT_s`.
   * - ``"dGamma/dTd"``
     - Electron-energy-asymmetry spectrum :math:`d\Gamma/dT_d`.
   * - ``"dGamma/dTe1"``
     - Single-electron-energy spectrum :math:`d\Gamma/dT_{e1}`.
   * - ``"ang_cor"``
     - Electron–electron angular correlation spectrum
       :math:`d\Gamma/d\cos\theta`.
   * - ``"Fermi+V"``
     - Fermi-function and potential diagnostics.
   * - ``"wavefunctions"``
     - Electron radial-wavefunction diagnostics.

Correction flags
----------------

All flags are optional and default to ``false``.

.. list-table::
   :header-rows: 1
   :widths: 28 8 64

   * - Flag
     - Required
     - Description
   * - ``full_pr``
     - —
     - Retains finite :math:`p r_N` dependence in
       :func:`~helpers.electromagnetics.electrostatic_analytical.analytical_fermi`.
       Only affects ``"analytical_fermi"``.
   * - ``hard_radcorr``
     - —
     - Applies the hard correction from Plestid & Hill
       :cite:`hill2024field` in the analytic treatment. Only valid for
       :math:`\kappa = -1`.
   * - ``radiative_correction``
     - —
     - Enables the :math:`\mathcal{O}(\alpha)` Sirlin radiative
       correction. Requires ``renormalisation_scale`` to be set.
   * - ``pion_correction``
     - —
     - Reserved. Validated but not yet active.
   * - ``weak_magnetism``
     - —
     - Reserved. Validated but not yet active.
   * - ``double_fermi``
     - —
     - Reserved. Validated but not yet active.

.. _custom-input-files:

Custom input files
------------------

The optional ``custom_input`` dictionary maps keys to paths of
comma-separated numeric files.

.. list-table::
   :header-rows: 1
   :widths: 22 50 28

   * - Key
     - Columns
     - Notes
   * - ``"custom_pot"``
     - :math:`r` [fm], :math:`V(r)` [MeV]
     - Required by ``"custom_potential"``.
   * - ``"custom_mesh"``
     - :math:`r` [fm]
     - All values must be :math:`> 0`.
   * - ``"custom_energy"``
     - :math:`T_e` [MeV]
     - All values must be :math:`> 0`.
   * - ``"custom_fermi"``
     - :math:`F`, :math:`E` [dimensionless]
     - Required by ``"custom_fermi"``. Not yet active.

.. note::

   ``"custom_fermi"`` is validated but its calculation pathway is not yet
   implemented in the main workflow.

Functions
---------

.. automodule:: helpers.io.input
   :members:
   :member-order: bysource
