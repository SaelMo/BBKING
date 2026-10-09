Nuclear models
===============

**Module:** ``helpers.nuclear.nuclear_models``

.. module:: helpers.nuclear.nuclear_models
  :no-index:
.. currentmodule:: helpers.nuclear.nuclear_models

This module provides nuclear structure input for BBKING calculations:
the axial-vector coupling :math:`g_A`, the leading Gamow-Teller matrix
element :math:`M_{\rm GT}`, the decay Q value, and the higher-order
expansion ratios :math:`\xi_{31}` and :math:`\xi_{51}` that enter
:ref:`integrated rate <eq-integrated-rate>`.

Three nuclear models are currently supported:

.. list-table::
   :header-rows: 1
   :widths: 35 15 50

   * - Function
     - Model
     - Description
   * - :func:`QRPA_simko_2018`
     - pnQRPA
     - Šimković et al. :cite:`vsimkovic2018improved`. Supported isotopes:
       :math:`^{136}`\ Xe, :math:`^{100}`\ Mo.
   * - :func:`NSM_menen_2018`
     - NSM
     - Nuclear shell model, Menéndez et al. :cite:`dekens_neutrinoless_2024`.
       :math:`\xi_{31}` and :math:`\xi_{51}` computed from tabulated
       intermediate-state energies and matrix elements. Supported isotopes:
       :math:`^{48}`\ Ca, :math:`^{76}`\ Ge.
   * - :func:`IBM_kotil_2013`
     - IBM-2
     - Interacting boson model, Kotila & Iachello :cite:`barea2013nuclear`.
       Applies the maximal-quenching prescription
       :math:`g_A = 1.269\,A^{-0.18}`. Supported isotope:
       :math:`^{136}`\ Xe.

A custom nuclear model can also be supplied directly via the ``nuclear_model``
configuration key as a dictionary with keys ``gA``, ``MGT1``, and ``Q`` (and
optionally ``xi31``, ``xi51`` for ``nuclear_order > 0``).

.. rubric:: Functions

.. automodule:: helpers.nuclear.nuclear_models
   :members:
   :member-order: bysource
