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
| ``proton_number``     | Proton number :math:`Z` of the parent        |
|                       | isotope; the daughter has :math:`Z+2`.       |
+-----------------------+----------------------------------------------+
| ``nucleon_number``    | Mass number :math:`A`, shared by parent and  |
|                       | daughter (isobaric transition).              |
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
| ``electrostatic_model``   | ``"analytical_fermi"``.                          |
+---------------------------+--------------------------------------------------+
| ``kappa``                 | ``-1``.                                          |
+---------------------------+--------------------------------------------------+
| ``energy_bin_width``      | ``0.1`` MeV.                                     |
+---------------------------+--------------------------------------------------+
| ``output_mode``           | ``["T1/2", "dGamma/dTee"]``.                     |
+---------------------------+--------------------------------------------------+

Supported output modes are ``T1/2``, ``dGamma/dTee``, ``ang_cor``, and
``Fermi+V``. See :ref:`output-modes` for the full list.

Custom files
------------

``custom_input`` may contain:

* ``custom_energy``: one strictly increasing kinetic-energy column [MeV];
* ``custom_pot``: two columns, :math:`r` [fm] and :math:`V(r)` [MeV];
* ``custom_mesh``: one strictly increasing radial-grid column [fm].

``custom_pot`` is required with ``electrostatic_model = "custom_potential"``.
``custom_energy`` must cover the full interval from the endpoint tolerance to
the decay Q value.

See :ref:`custom-input-files` for column specifications and validation rules.
