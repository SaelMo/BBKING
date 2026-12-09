Physics scope
=============

The alpha workflow evaluates the allowed :math:`2\nu\beta^-\beta^-` phase
space with a Gamow--Teller matrix element, optional Šimković expansion terms,
and charge/current electromagnetic factors.

The integrated rate is evaluated as

.. _eq-integrated-rate:

.. math::

   \Gamma =
   \ln(2)\,g_A^4 M_{\mathrm{GT}}^2
   \left[
      G_0 + \xi_{31}G_2
      + \frac{\xi_{31}^2}{3}G_{22}
      + \left(\xi_{51}+\frac{\xi_{31}^2}{3}\right)G_4
      + \ldots
   \right].

The repository's detailed derivation and wider physics discussion are
maintained in ``physics_manual/main.pdf``. The Read the Docs pages document
executable behaviour and configuration rather than duplicating that manual.
The equation above shows the rate expansion; enabled chiral and
weak-magnetism corrections modify its energy-spectrum coefficients, while the
implemented radiative correction affects the leading energy-spectrum term.
These corrections are not currently available for angular observables.
