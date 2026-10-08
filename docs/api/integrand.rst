Integrand module
================

.. module:: helpers.integrand

The integrand module calculates two-neutrino double-beta-decay phase-space
factors, differential decay rates, electron energy spectra, and
angular-correlation observables.

It combines the electron electromagnetic factors with the kinematic phase
space and the nuclear-expansion coefficients of the Šimković formalism.
The module supports the phase-space-factor hierarchy required for nuclear
expansion orders zero through two.

Phase-space factors
-------------------

The :func:`GH` function calculates the G and H phase-space factors used by
the integrated decay-rate and angular-correlation observables.

G factors describe the energy-spectrum contribution. H factors describe the
corresponding angular-correlation contribution.

The available phase-space labels are:

+-----------+------------------------------------------------------+
| Label     | Description                                          |
+===========+======================================================+
| ``"0"``   | Leading phase-space factor.                          |
+-----------+------------------------------------------------------+
| ``"2"``   | First higher-order nuclear-expansion contribution.   |
+-----------+------------------------------------------------------+
| ``"22"``  | Quadratic contribution from the first correction.    |
+-----------+------------------------------------------------------+
| ``"4"``   | Next higher-order nuclear-expansion contribution.    |
+-----------+------------------------------------------------------+

Nuclear expansion order
-----------------------

The ``nuclear_order`` configuration value determines which factors are
calculated by :func:`GH`.

+--------------------+------------------------------------------------+
| Nuclear order      | Calculated phase-space-factor labels           |
+====================+================================================+
| ``0``              | ``"0"``                                        |
+--------------------+------------------------------------------------+
| ``1``              | ``"0"``, ``"2"``                               |
+--------------------+------------------------------------------------+
| ``2``              | ``"0"``, ``"2"``, ``"22"``, ``"4"``            |
+--------------------+------------------------------------------------+

Electromagnetic factors
-----------------------

The phase-space integrals require two energy-dependent electron factors:

+-----------+----------------------------------------------------------+
| Factor    | Description                                              |
+===========+==========================================================+
| ``F``     | Charge-density electron factor. Used in G factors and    |
|           | energy-spectrum observables.                             |
+-----------+----------------------------------------------------------+
| ``E``     | Current-density electron factor. Used in H factors and   |
|           | angular-correlation observables.                         |
+-----------+----------------------------------------------------------+

Both factors are evaluated on the kinetic-electron-energy grid and are
interpolated with bounded cubic splines during the phase-space integration.

Kinematic coordinates
---------------------

Several differential observables use normalized electron-energy variables.

+--------------+-------------------------------------------------------+
| Quantity     | Description                                           |
+==============+=======================================================+
| ``Teehat``   | Summed electron kinetic energy divided by the decay   |
|              | Q value.                                              |
+--------------+-------------------------------------------------------+
| ``Tdhat``    | Electron kinetic-energy asymmetry.                    |
+--------------+-------------------------------------------------------+
| ``y12``      | Cosine of the opening angle between the electrons.    |
+--------------+-------------------------------------------------------+

The physical kinematic region requires ``0 <= Teehat <= 1``,
``abs(Tdhat) <= 1``, non-negative individual kinetic energies, and
``-1 <= y12 <= 1``.

Integrated observables
----------------------

The following functions combine phase-space factors into integrated
observables.

+----------------+------------------------------------------------------+
| Function       | Description                                          |
+================+======================================================+
| :func:`GH`     | Calculates the requested G and H phase-space factors.|
+----------------+------------------------------------------------------+
| :func:`K_total`| Calculates the integrated electron                   |
|                | angular-correlation coefficient.                     |
+----------------+------------------------------------------------------+
| :func:`decay_rate` | Calculates the total two-neutrino decay rate.    |
+----------------+------------------------------------------------------+
| :func:`half_life` | Converts a decay rate in natural units into a     |
|                | half-life in years.                                  |
+----------------+------------------------------------------------------+

Differential observables
------------------------

The module also provides differential quantities for constructing spectra
and angular distributions.

+-----------------------+------------------------------------------------+
| Function              | Description                                    |
+=======================+================================================+
| :func:`dGamma`        | Differential decay rate in normalized energy   |
|                       | coordinates and opening angle.                 |
+-----------------------+------------------------------------------------+
| :func:`kappa`         | Differential electron angular-correlation      |
|                       | coefficient.                                   |
+-----------------------+------------------------------------------------+
| :func:`spectrum_Tee`  | Summed-electron kinetic-energy spectrum.       |
+-----------------------+------------------------------------------------+
| :func:`spectrum_Tdiff`| Reserved interface for the electron-energy     |
|                       | asymmetry spectrum. This function is not yet   |
|                       | implemented.                                   |
+-----------------------+------------------------------------------------+

Units
-----

Energies, masses, and rates are evaluated in natural MeV units internally.
The :func:`half_life` function performs the conversion to years using the
reduced Planck constant and the seconds-to-years conversion factor.

References
----------

Šimković et al., Phys. Rev. C 97, 034315 (2018).

Functions
---------

.. automodule:: helpers.integrand
   :members: