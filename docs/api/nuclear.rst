Nuclear modules
===============

This section documents the modules that provide BBKING's nuclear-model
inputs, nuclear radii, and other nuclear quantities. A complete
nuclear-model configuration supplies the axial-vector coupling
:math:`g_A`, the leading Gamow-Teller matrix element :math:`M_{\rm GT}`,
the decay :math:`Q` value, and the higher-order expansion ratios
:math:`\xi_{31}` and :math:`\xi_{51}` used in the
:ref:`integrated rate <eq-integrated-rate>`.

Not all model functions currently return every quantity required by the
main workflow. See the status notes in :doc:`nuclear/models`.

.. toctree::
   :maxdepth: 1

   Nuclear models <nuclear/models>
   Nuclear radius <nuclear/radius>
   Fermi matrix elements <nuclear/fermi>
   Chiral corrections <nuclear/chiral>