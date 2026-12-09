Nuclear models
===============

**Module:** ``helpers.nuclear.nuclear_models``

.. module:: helpers.nuclear.nuclear_models
   :no-index:

.. currentmodule:: helpers.nuclear.nuclear_models

This module provides nuclear parameters used by the decay-rate calculation:
the axial-vector coupling :math:`g_A`, the leading Gamow-Teller matrix
element, the decay :math:`Q` value, and (for applicable models) expansion
ratios :math:`\xi_{31}` and :math:`\xi_{51}`.

Available functions
-------------------

.. list-table::
   :header-rows: 1
   :widths: 32 24 44

   * - Function
     - Data/model
     - Current scope
   * - :func:`QRPA_simko_2018`
     - QRPA, :cite:`vsimkovic2018improved`.
     - Returns complete inputs for :math:`{}^{48}\mathrm{Ca}`,
       :math:`{}^{76}\mathrm{Ge}`, :math:`{}^{82}\mathrm{Se}`,
       :math:`{}^{96}\mathrm{Zr}`, :math:`{}^{100}\mathrm{Mo}`,
       :math:`{}^{116}\mathrm{Cd}`, :math:`{}^{130}\mathrm{Te}`,
       :math:`{}^{136}\mathrm{Xe}` and :math:`{}^{150}\mathrm{Nd}`.
       ``order`` controls which expansion ratios are returned.
   * - :func:`IBM_kotil_2013`
     - IBM-2, :cite:`kotila2012phase`.
     - Returns complete inputs for :math:`{}^{76}\mathrm{Ge}` and
       :math:`{}^{136}\mathrm{Xe}`.
       Uses :math:`g_A=1.269 A^{-0.18}` and returns zero expansion ratios.
   * - :func:`pnQRPA_suhon_2015`
     - QRPA, Suhonen et al.
     - Currently returns only ``gA`` and ``MGT1`` for
       :math:`{}^{136}\mathrm{Xe}`; it does not return the ``Q`` value
       required by the main setup pipeline.
   * - :func:`NSM_menen_2018`
     - Nuclear shell model
     - Accepts both ``"2nbb"`` and ``"0nbb"`` as mode arguments, but
       currently uses the same intermediate-state sums for both.
       The implemented calculation returns 2νββ expansion parameters.
       Complete outputs are available for :math:`{}^{76}\mathrm{Ge}` and
       :math:`{}^{136}\mathrm{Xe}`. Although :math:`{}^{48}\mathrm{Ca}`
       data are present, no GT quenching factor is defined for this
       isotope, so the function raises a ``ValueError``.

``QRPA_simko_2018`` is the nuclear-model function used in the Xe-136
end-to-end example. The configuration validator also accepts a dictionary
for ``nuclear_model``, but the main setup currently treats that value as a
function name; dictionary-based custom models are therefore not usable
through the CLI.

Functions
---------

.. automodule:: helpers.nuclear.nuclear_models
   :members:
   :member-order: bysource
