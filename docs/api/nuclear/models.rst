Nuclear models
===============

**Module:** ``helpers.nuclear.nuclear_models``

.. module:: helpers.nuclear.nuclear_models
   :no-index:

.. currentmodule:: helpers.nuclear.nuclear_models

This module provides nuclear parameters used by the decay-rate calculation,
including the axial-vector coupling :math:`g_A`, the leading Gamow-Teller
matrix element, the decay :math:`Q` value, and, for applicable models, the
expansion ratios :math:`\xi_{31}` and :math:`\xi_{51}`.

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
     - Returns inputs for :math:`{}^{48}\mathrm{Ca}`,
       :math:`{}^{76}\mathrm{Ge}`, :math:`{}^{82}\mathrm{Se}`,
       :math:`{}^{96}\mathrm{Zr}`, :math:`{}^{100}\mathrm{Mo}`,
       :math:`{}^{116}\mathrm{Cd}`, :math:`{}^{130}\mathrm{Te}`,
       :math:`{}^{136}\mathrm{Xe}`, and :math:`{}^{150}\mathrm{Nd}`.
       ``order`` controls which expansion ratios are nonzero.
   * - :func:`IBM_kotil_2013`
     - IBM-2, :cite:`kotila2012phase`.
     - Returns inputs for :math:`{}^{76}\mathrm{Ge}` and
       :math:`{}^{136}\mathrm{Xe}`. Uses
       :math:`g_A=1.269 A^{-0.18}` and returns zero expansion ratios.
       The ``order`` argument does not affect the result.
   * - :func:`NSM_menen_2018`
     - Nuclear shell model
     - Accepts ``"2nbb"`` and ``"0nbb"`` as mode arguments, but uses the
       same intermediate-state sums for both and returns 2νββ parameters.
       Complete outputs are available for :math:`{}^{76}\mathrm{Ge}` and
       :math:`{}^{136}\mathrm{Xe}`. Although data are present for
       :math:`{}^{48}\mathrm{Ca}`, the function raises ``ValueError``
       because no GT quenching factor is defined for that isotope.
   * - :func:`custom_nme`
     - User-specified matrix elements
     - Accepts a user-specified ``MGT1`` and, depending on ``order``,
       ``xi31`` and ``xi51``. It takes the isotope's ``Q`` value from
       :func:`QRPA_simko_2018`.

``Q`` values are returned in MeV. The expansion ``order`` is 0, 1, or 2:
order 0 sets both ratios to zero, order 1 returns ``xi31``, and order 2
returns both ``xi31`` and ``xi51``.
