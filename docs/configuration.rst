.. _configuration:

Configuration
=============

BBKING reads a JSON configuration file supplied with ``--config``. Run
commands from the repository root. 

The current calculation pipeline supports the ``"2nbb"`` interaction.
Other interaction strings and some model names are recognized by validation
but are not implemented as end-to-end calculation modes.

Required fields
---------------

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Field
     - Definition
   * - ``output_folder``
     - Writable directory for persistent result files. It is created if it
       does not exist.
   * - ``interaction``
     - Specific interaction type. 
       Use ``"2nbb"`` for the implemented two-neutrino double-beta-decay workflow.
   * - ``nuclear_model``
     - A nuclear-model function name. ``"QRPA_simko_2018"`` is used by the
       Xe-136 example; see :doc:`api/nuclear/models` for the other model
       functions and their current scope.
   * - ``proton_number``
     - Parent proton number :math:`Z`.
   * - ``nucleon_number``
     - Nucleon number of isotope :math:`A`.
   * - ``electrostatic_model``
     - Fermi-function treatment; see :ref:`electrostatic-models`.

Optional fields
---------------

.. list-table::
   :header-rows: 1
   :widths: 27 20 53

   * - Field
     - Default
     - Meaning
   * - ``project_name``
     - JSON filename stem
     - Label used in persistent output filenames.
   * - ``nuclear_order``
     - ``0``
     - Expansion order, ``0``, ``1``, or ``2``.
   * - ``rN``
     - ``"empirical"``
     - Nuclear radius as a positive floating-point value in
       :math:`\text{MeV}^{-1}` (for example, ``4.8``), or
       ``"empirical"`` / ``"measured"``. For conversion from/to MeV see the ``BBKING/helpers/constants.py`` module.
   * - ``kappa``
     - ``-1``
     - Dirac angular-momentum quantum number; accepted values are ``-1``,
       ``1``, and ``2``. The analytic model implements only
       :math:`|\kappa|=1`.
   * - ``energy_bin_width``
     - ``0.1``
     - Positive kinetic-energy grid spacing in MeV when no custom energy
       grid is supplied.
   * - ``output_mode``
     - ``["T1/2", "dGamma/dTee"]``
     - String or list of strings accepted by validation. Available labels are
       listed in :ref:`output-modes`; the current main pipeline always writes
       its scalar and summed-spectrum results.
   * - ``debug``
     - ``false``
     - Retain the temporary ``o/`` work directory instead of removing it.
   * - ``radiative_correction``
     - ``false``
     - Apply the leading radiative correction to the supported
       energy-spectrum calculation. ``mu`` may be set
       when this flag is enabled.
   * - ``exchange_correction``
     - ``false``
     - Include the atomic-exchange correction, calculated using DHFS and
       RADIAL continuum wavefunctions. See
       :doc:`api/electromagnetism/exchange`.
   * - ``mu``
     - ``false``
     - Scale :math:`\mu` in MeV, between 1 and 1000. When false, the
       radiative module selects its default scale.
   * - ``pion_exchange``
     - ``false``
     - Enable the implemented pion-exchange nuclear correction.
   * - ``double_fermi``
     - ``false``
     - Include the Fermi pion-exchange contribution; requires
       ``pion_exchange``.
   * - ``weak_magnetism``
     - ``false``
     - Enable the implemented weak-magnetism correction.
   * - ``full_pr``, ``hard_radcorr``
     - ``false``
     - Analytic electrostatic-model options. ``hard_radcorr`` requires
       ``kappa = -1``.

Chiral and weak-magnetism corrections cannot currently be combined with
angular observables.

.. _electrostatic-models:

Electrostatic models
--------------------

The configuration validator recognizes the following ``electrostatic_model``
values:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Value
     - Status
   * - ``"none"``
     - Active; sets both electron factors to unity.
   * - ``"analytical_fermi"``
     - Active; analytic point-Coulomb Dirac factors. See
       :doc:`api/electromagnetism/analytical`.
   * - ``"radial_fermi"``
     - Active numerical point-Coulomb calculation using RADIAL. See
       :doc:`api/electromagnetism/numerical`.
   * - ``"finite_size_tf_fermi"``
     - Active numerical finite-size, Thomas-Fermi-screened calculation using
       RADIAL.
   * - ``"DHFS"``
     - Active numerical calculation using a daughter-atom potential generated
       by DHFS and electron factors calculated with RADIAL. See
       :doc:`api/electromagnetism/numerical` and
       :doc:`api/electromagnetism/dhfs`.
   * - ``"custom_potential"``
     - Active numerical pathway. Set ``custom_input["custom_pot"]`` to a
       headered two-column CSV. An optional headered one-column mesh may be
       supplied as ``custom_input["custom_mesh"]``. See
       :ref:`custom-input-files`.
   * - ``"custom_fermi"``
     - Accepted by validation only; no calculation pathway is implemented.

.. _output-modes:

Output modes
------------

Validation accepts these labels:

* ``"T1/2"``
* ``"dGamma/dTee"``
* ``"dGamma/dTd"``
* ``"dGamma/dTe1"``
* ``"ang_cor"``
* ``"Fermi+V"``
* ``"wavefunctions"``

The current main workflow always computes and saves the total-rate scalars
and summed-electron spectrum. ``"ang_cor"`` requests the H phase-space
factors; the other labels are accepted configuration values but do not
currently select additional output files.

.. _custom-input-files:

Custom input
------------

Custom file paths are given in the ``custom_input`` object. Paths are
interpreted relative to the current working directory. For examples of
custom files, see the files under ``BBKING/examples/custom_pot_example/``.

.. list-table::
   :header-rows: 1
   :widths: 24 24 52

   * - Key
     - File format
     - Details
   * - ``custom_pot``
     - One header row, then two numeric CSV columns
     - Radial coordinate :math:`r` in :math:`\text{MeV}^{-1}` and
       dimensionless :math:`rV(r)`. Required when
       ``electrostatic_model`` is ``"custom_potential"``.
   * - ``custom_mesh``
     - One header row, then one numeric CSV column
     - Optional radial mesh :math:`r` in :math:`\text{MeV}^{-1}`. The mesh
       is used with a custom potential when provided.
   * - ``custom_energy``
     - Numeric CSV column, without a header
     - Kinetic-energy grid in MeV. Its last value must match the decay
       :math:`Q` value.
   * - ``custom_fermi``
     - Two numeric CSV columns
     - Reserved for a custom :math:`(F,E)` table; accepted by validation
       but not implemented in the calculation pipeline.

The potential and mesh readers skip exactly the first row, so include one
header row in each of those files. Validation uses the same header convention.
The numerical interface converts these inputs to RADIAL format and writes
the intermediate ``pot`` and optional ``msh`` files in the temporary
``o/`` directory, where the RADIAL batch inputs expect to find them.

Output files
------------

The main workflow writes these persistent files directly into
``output_folder``:

* ``config_<project_name>.json`` — resolved configuration;
* ``scalars_<project_name>.json`` — phase-space factors, decay rate, and
  half-life;
* ``spectrum_<project_name>.csv`` — summed-electron kinetic-energy spectrum.

The temporary directory ``o/`` contains intermediate data and is removed
unless ``debug`` is true.
