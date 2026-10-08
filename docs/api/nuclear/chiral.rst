Chiral and weak-magnetism corrections
==============================================================

**Module:** ``helpers.nuclear.nuclear_chiral``

This module provides pion-exchange nuclear matrix elements and correction
routines for two-neutrino double-beta decay. Two classes of beyond-leading-order
nuclear effects are implemented: **pion-exchange chiral corrections** and
**weak-magnetism corrections**.

Pion-exchange chiral corrections
---------------------------------

At next-to-leading order in chiral perturbation theory, two-body
pion-exchange currents generate corrections to the Gamow-Teller operator.
These are parameterised by three nuclear matrix elements:

- :math:`M_{AA}`: axial-axial contact contribution.
- :math:`M_{AP}`: axial-pseudoscalar contribution.
- :math:`M_{PP}`: pseudoscalar-pseudoscalar contribution.

These enter the chiral shift :func:`chiral_shift` through the combination

.. math::

   \varepsilon_{GT} = \frac{m_e\, g_A^2}{6 F_\pi^2}
   \frac{1}{4\pi r_N}
   \left( M_{AA} - M_{AP} + 4 M_{PP} \right),

which corrects the leading Gamow-Teller matrix element via multiplicative
shifts :math:`\delta_0` and :math:`\delta_2` applied to the zeroth- and
second-order phase-space contributions respectively.

The Feynman diagrams contributing at this order can be seen below. 
Gray ellipses denote the initial- and final-state nuclear wave functions, 
whereas the blue ellipse denotes strong interactions among intermediate nucleons that generate nuclear excited states.
The LO diagram (a) describes two nucleons (double lines) undergoing β-decay
into an electron (red lines) and anti-neutrinos (single black lines) through LO weak vertices (black dots).
Diagram (b) involves a subleading β-decay vertex from weak magnetism.
Diagrams (c)-(e) correspond to pion-exchange double-weak currents (pions are denoted by dashed lines).
Finally diagram (f) describes a double-weak contact term that renormalizes diagrams (c)-(e).

.. figure:: _static/2nubb_NLO_v2.png
   :width: 60%
   :align: center

   Diagrams contributing to :math:`2\nu\beta\beta` at NLO.

Weak-magnetism correction
--------------------------

The weak-magnetism term arises from the magnetic moment of the nucleon
and enters through the vector current at order :math:`q/m_N`. The
correction factor computed by :func:`A_wm` is

.. math::

   A_{WM}(E_1, E_2) = \frac{2\,g_M}{3\,m_N\,g_A}
   \,(E_1 + E_2)\,\frac{2 E_1 E_2 - m_e^2}{E_1 E_2},

where :math:`g_M = 4.7` is the isovector magnetic coupling. This
correction modifies the effective Gamow-Teller matrix element and enters
the differential decay rate through the electron-energy-dependent
prefactor.

The Feynman diagram contributing here is a single-nucleon weak-vector
current vertex with an additional photon line attached to the nucleon,
representing the anomalous magnetic moment of the nucleon. No virtual
pion propagator appears.

.. currentmodule:: helpers.nuclear.nuclear_chiral

.. rubric:: Functions

.. automodule:: helpers.nuclear.nuclear_chiral
   :members:
   :member-order: bysource