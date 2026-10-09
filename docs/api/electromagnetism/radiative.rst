Radiative corrections
=====================

**Module:** ``helpers.electromagnetics.radiative_corrections``

.. module:: helpers.electromagnetics.radiative_corrections
   :no-index:
.. currentmodule:: helpers.electromagnetics.radiative_corrections

This module implements the leading-order :math:`\mathcal{O}(\alpha)`
radiative correction to the two-neutrino double-beta decay rate following
de Vries et al. :cite:`de2026radiative`.

The correction is applied as a multiplicative factor on the differential
decay rate integrand. The main interface is :func:`radiative_correction`,
which returns

.. math::

   1 + \frac{\alpha}{2\pi}\, g_{\rm Sirlin}(E_{e_1}, E_{e_2}, y_{12}; Q, \mu),

where :math:`g_{\rm Sirlin}` is computed by :func:`gSirlin` and
:math:`\mu` is the 't Hooft renormalisation scale set via
``renormalisation_scale`` in the configuration.

The Sirlin function depends on the electron speeds
:math:`\beta_1, \beta_2`, the opening angle
:math:`y_{12} = \cos\theta_{12}`, and the neutrino energy release
:math:`Q_{\nu} = Q + 2m_e - E_{e_1} - E_{e_2}`. The dimensionally
regularised angular integral is evaluated by :func:`Ieps` using the
dilogarithm :func:`Li2`.

The renormalised vector coupling :math:`g_V(\mu)` is returned by
:func:`gV`, which interpolates a precomputed table stored in
``helpers/electromagnetics/data/gV.dat``.

.. note::

   Radiative corrections are currently applied only to :math:`G_0` and
   the summed-electron energy spectrum. The H factors and higher-order G
   factors (:math:`G_2, G_{22}, G_4`) are evaluated at tree level.

.. rubric:: Functions

.. automodule:: helpers.electromagnetics.radiative_corrections
   :members:
   :member-order: bysource
