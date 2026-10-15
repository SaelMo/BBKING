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
     - QRPA, Šimković et al.
     - Returns complete inputs for :math:`^{48}`Ca, :math:`^{76}`Ge,
       :math:`^{82}`Se, :math:`^{96}`Zr, :math:`^{100}`Mo,
       :math:`^{116}`Cd, :math:`^{130}`Te, and :math:`^{136}`Xe.
       ``order`` controls which expansion ratios are returned.
   * - :func:`IBM_kotil_2013`
     - IBM-2, Kotila et al.
     - Returns complete inputs for :math:`^{76}`Ge and :math:`^{136}`Xe.
       Uses :math:`g_A=1.269 A^{-0.18}` and returns zero expansion ratios.
   * - :func:`pnQRPA_suhon_2015`
     - QRPA, Suhonen et al.
     - Currently returns only ``gA`` and ``MGT1`` for :math:`^{136}`Xe; it
       does not return the ``Q`` value required by the main setup pipeline.
   * - :func:`NSM_menen_2018`
     - Nuclear shell model
     - Contains tabulated intermediate-state data, but its current mode
       check rejects both ``"2nbb"`` and ``"0nbb"``. Treat this function as
       unavailable in the calculation pipeline.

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
