Input module
============================

.. module:: helpers.io.input

The input module parses command-line arguments and handles loading and
validating the BBKING configuration file. It ensures that the
configuration passed to a calculation is valid and internally consistent.

Configuration handling
----------------------
BBKING accepts a JSON configuration file. The configuration is
loaded by :func:`load_config` and validated by
:func:`validate_config`.

Validation Reference
--------------------

The following configuration fields are validated by :func:`validate_config`.

Required fields
~~~~~~~~~~~~~~~

+-------------------------+----------------+---------------------------------------------+
| Field                   | Type           | Allowed values or requirements              |
+=========================+================+=============================================+
| ``output_folder``       | string         | A writable path; created if it does not     |
|                         |                | exist.                                      |
+-------------------------+----------------+---------------------------------------------+
| ``interaction``         | string         | ``"2nbb"``                                  |
+-------------------------+----------------+---------------------------------------------+
| ``proton_number``       | int            | Integer from 1 through 136.                 |
+-------------------------+----------------+---------------------------------------------+
| ``nucleon_number``      | int            | Integer from 1 through 294.                 |
+-------------------------+----------------+---------------------------------------------+
| ``nuclear_model``       | string or dict | A supported model name, or a dictionary     |
|                         |                | containing ``gA``, ``MGT1``, and ``Q``.     |
+-------------------------+----------------+---------------------------------------------+
| ``electrostatic_model`` | string         | A supported electrostatic model.            |
+-------------------------+----------------+---------------------------------------------+

Optional fields
~~~~~~~~~~~~~~~

+-------------------------+------------------------+-------------------------------------------------------------+
| Field                   | Type                   | Allowed values or requirements                              |
+=========================+========================+=============================================================+
| ``project_name``        | string                 | Defaults to the JSON filename without ``.json``.            |
+-------------------------+------------------------+-------------------------------------------------------------+
| ``nuclear_order``       | int                    | Defaults to ``0``. Allowed values: ``0``, ``1``, and ``2``. |
+-------------------------+------------------------+-------------------------------------------------------------+
| ``rN``                  | int, float, or string  | A non-negative numeric value, ``"empirical"``, or           |
|                         |                        | ``"measured"``.                                             |
+-------------------------+------------------------+-------------------------------------------------------------+
| ``kappa``               | int                    | Defaults to ``-1``. Allowed values: ``-1``, ``1``, and      |
|                         |                        | ``2``.                                                      |
+-------------------------+------------------------+-------------------------------------------------------------+
| ``energy_bin_width``    | int or float           | Defaults to ``0.1``. Must be positive.                      |
+-------------------------+------------------------+-------------------------------------------------------------+
| ``output_mode``         | string or list[string] | A single output mode or a list of supported modes. Defaults |
|                         |                        | to ``["T1/2", "dGamma/dTee"]``.                             |
+-------------------------+------------------------+-------------------------------------------------------------+
| ``debug``               | bool                   | Defaults to ``False``.                                      |
+-------------------------+------------------------+-------------------------------------------------------------+

Electrostatic models
--------------------

The ``electrostatic_model`` field selects the treatment of the emitted
electron wavefunctions.

+---------------------------+------------------------------------------------+
| Model                     | Description                                    |
+===========================+================================================+
| ``"none"``                | Free-electron treatment with unit factors.     |
+---------------------------+------------------------------------------------+
| ``"analytical_fermi"``    | Analytic point-Coulomb Dirac electron factors. |
+---------------------------+------------------------------------------------+
| ``"radial_fermi"``        | Numerical point-Coulomb Dirac calculation.     |
+---------------------------+------------------------------------------------+
| ``"finite_size_tf_fermi"``| Numerical finite-size calculation with         |
|                           | Thomas-Fermi atomic screening.                 |
+---------------------------+------------------------------------------------+
| ``"custom_potential"``    | Numerical calculation using a user-supplied    |
|                           | radial potential and optional mesh.            |
+---------------------------+------------------------------------------------+

Output modes
------------

The ``output_mode`` field accepts one mode or a list containing any of the
following modes:

+--------------------+----------------------------------------------------+
| Mode               | Description                                        |
+====================+====================================================+
| ``"T1/2"``         | Half-life output.                                  |
+--------------------+----------------------------------------------------+
| ``"dGamma/dTee"``  | Summed-electron-energy spectrum.                   |
+--------------------+----------------------------------------------------+
| ``"dGamma/dTd"``   | Electron-energy-difference spectrum.               |
+--------------------+----------------------------------------------------+
| ``"dGamma/dTe1"``  | Single-electron-energy spectrum.                   |
+--------------------+----------------------------------------------------+
| ``"ang_cor"``      | Angular-correlation output.                        |
+--------------------+----------------------------------------------------+
| ``"Fermi+V"``      | Electron Fermi-function and potential output.      |
+--------------------+----------------------------------------------------+
| ``"wavefunctions"``| Electron radial-wavefunction output.               |
+--------------------+----------------------------------------------------+

Custom input files
------------------

The optional ``custom_input`` dictionary may contain paths to custom CSV
files. The accepted keys and expected number of numeric columns are:

+--------------------+------------------+
| Key                | Required columns |
+====================+==================+
| ``"custom_pot"``   | 2                |
+--------------------+------------------+
| ``"custom_mesh"``  | 1                |
+--------------------+------------------+
| ``"custom_energy"``| 1                |
+--------------------+------------------+
| ``"custom_fermi"`` | 2                |
+--------------------+------------------+

All custom-input files must exist, be readable as comma-separated numeric
data, and contain the required number of columns. Values in
``"custom_mesh"`` and ``"custom_energy"`` must be strictly positive.

``custom_potential`` requires ``custom_input["custom_pot"]``, while
``custom_fermi`` requires ``custom_input["custom_fermi"]``.

.. note::

   ``"custom_fermi"`` is currently validated as a configuration option, but
   its electromagnetic-factor calculation pathway must be implemented in the
   main calculation workflow before it can be used successfully.

Optional correction flags
-------------------------

The following flags are optional and default to ``False``.

+---------------------------+-------------------------------------------------------+
| Flag                      | Current behaviour                                     |
+===========================+=======================================================+
| ``full_pr``               | Uses the full radial-momentum dependence in the       |
|                           | analytic point-Coulomb calculation.                   |
+---------------------------+-------------------------------------------------------+
| ``hard_radcorr``          | Applies the hard finite-size/radiative correction in  |
|                           | the analytic treatment. Only valid for ``kappa=-1``.  |
+---------------------------+-------------------------------------------------------+
| ``radiative_correction``  | Reserved correction flag. Validated and stored, but   |
|                           | not yet applied by the current calculation pipeline.  |
+---------------------------+-------------------------------------------------------+
| ``double_fermi``          | Reserved correction flag. Validated and stored, but   |
|                           | not yet applied by the current calculation pipeline.  |
+---------------------------+-------------------------------------------------------+
| ``pion_correction``       | Reserved correction flag. Validated and stored, but   |
|                           | not yet applied by the current calculation pipeline.  |
+---------------------------+-------------------------------------------------------+
| ``weak_magnetism``        | Reserved correction flag. Validated and stored, but   |
|                           | not yet applied by the current calculation pipeline.  |
+---------------------------+-------------------------------------------------------+

Functions
---------

.. automodule:: helpers.io.input
   :members: