Chiral and weak-magnetism corrections
======================================

**Module:** ``helpers.nuclear.nuclear_chiral``

.. module:: helpers.nuclear.nuclear_chiral
   :no-index:
.. currentmodule:: helpers.nuclear.nuclear_chiral

This module provides pion-exchange nuclear matrix elements and correction
routines for two-neutrino double-beta decay. Two classes of
beyond-leading-order nuclear effects are implemented: **pion-exchange
chiral corrections** and **weak-magnetism corrections**.

Pion-exchange chiral corrections
---------------------------------

At next-to-leading order in chiral perturbation theory, two-body
pion-exchange currents generate corrections to the Gamow-Teller operator,
parameterised by three nuclear matrix elements:

- :math:`M_{AA}`: axial-axial contact contribution.
- :math:`M_{AP}`: axial-pseudoscalar contribution.
- :math:`M_{PP}`: pseudoscalar-pseudoscalar contribution.

These enter :func:`chiral_shift` through

.. math::

   \varepsilon_{GT} = \frac{m_e\, g_A^2}{6 F_\pi^2}
   \frac{1}{4\pi r_N}
   \left( M_{AA} - 2 M_{AP} + 4 M_{PP} \right),

producing multiplicative shifts :math:`\delta_0` and :math:`\delta_2`
applied to the zeroth- and second-order phase-space contributions
respectively (see :ref:`integrated rate <eq-integrated-rate>`).

The NLO diagrams contributing to this correction are shown below.

.. figure:: _static/2nubb_NLO_v2.png
   :width: 60%
   :align: center

   Diagrams contributing to :math:`2\nu\beta\beta` at NLO. Grey ellipses
   denote the nuclear wave functions; the blue ellipse denotes strong
   intermediate-state interactions. Diagram (a): LO Gamow-Teller
   transition. Diagram (b): weak-magnetism vertex. Diagrams (c)--(e):
   pion-exchange double-weak currents. Diagram (f): double-weak contact
   counterterm.

The tabulated pion-exchange matrix elements for supported isotopes are
returned by :func:`pnQRPA_suhon_2015_pion`.
The ``chiral_correction`` and ``weak_magnetism`` flags are applied to the
energy-spectrum phase-space factors; they are not currently supported with
angular observables. The configuration is updated with the correction
shifts and the weak-magnetism coefficient used by the rate calculation.

Weak-magnetism correction
--------------------------

The weak-magnetism term arises from the anomalous magnetic moment of the
nucleon and enters the vector current at order :math:`q/m_N`. The
correction factor computed by :func:`A_wm` is

.. math::

   A_{WM}(E_{e_1}, E_{e_2}) = \frac{2\,g_M}{3\,m_N\,g_A}
   \,(E_{e_1} + E_{e_2})\,\frac{2 E_{e_1} E_{e_2} - m_e^2}{E_{e_1} E_{e_2}},

where :math:`g_M = 4.7` is the isovector magnetic coupling. This
correction modifies the effective Gamow-Teller matrix element and enters
the differential decay rate through an electron-energy-dependent prefactor.

.. rubric:: Functions

.. automodule:: helpers.nuclear.nuclear_chiral
   :members:
   :member-order: bysource
