.. _configuration:

Configuration
=============

BBKING receives one JSON object. Relative paths are resolved relative to the
configuration file, not the current working directory.

Required fields
---------------

+-----------------------+----------------------------------------------+
| Key                   | Meaning                                      |
+=======================+==============================================+
| ``output_folder``     | Parent directory for persistent results.     |
+-----------------------+----------------------------------------------+
| ``interaction``       | ``"2nbb"`` in the alpha release.             |
+-----------------------+----------------------------------------------+
| ``nuclear_model``     | Built-in model name or custom NME dictionary.|
+-----------------------+----------------------------------------------+
| ``proton_number``     | Parent nuclear charge :math:`Z`.             |
+-----------------------+----------------------------------------------+
| ``nucleon_number``    | Parent mass number :math:`A`.                |
+-----------------------+----------------------------------------------+

Useful optional fields
----------------------

+---------------------------+--------------------------------------------------+
| Key                       | Default                                          |
+===========================+==================================================+
| ``project_name``          | JSON filename stem.                              |
+---------------------------+--------------------------------------------------+
| ``rN``                    | ``"empirical"``.                                 |
+---------------------------+--------------------------------------------------+
| ``nuclear_order``         | ``0``; supported values are ``0``, ``1``, ``2``. |
+---------------------------+--------------------------------------------------+
| ``electrostatic_model``   | ``"standard_fermi"``.                            |
+---------------------------+--------------------------------------------------+
| ``kappa``                 | ``-1``.                                          |
+---------------------------+--------------------------------------------------+
| ``energy_bin_width``      | ``0.1`` MeV.                                     |
+---------------------------+--------------------------------------------------+
| ``output_mode``           | ``["T1/2", "dGamma/dTee"]``.                     |
+---------------------------+--------------------------------------------------+

Supported output modes are ``T1/2``, ``dGamma/dTee``, ``ang_cor``, and
``Fermi+V``.

Custom files
------------

``custom_input`` may contain:

* ``custom_energy``: one strictly increasing kinetic-energy column in MeV;
* ``custom_pot``: two columns, ``r`` and ``rV(r)``;
* ``custom_mesh``: one strictly increasing radial-grid column.

``custom_pot`` is required with ``electrostatic_model = "custom_potential"``.
``custom_energy`` must cover the full interval from the endpoint tolerance to
the decay Q value.