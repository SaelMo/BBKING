Nuclear modules
===============

This section documents the modules that provide nuclear-model inputs and
nuclear quantities used by BBKING. A complete nuclear-model configuration supplies the
axial-vector coupling :math:`g_A`, the leading Gamow-Teller matrix element
:math:`M_{\rm GT}`, the decay Q value, and the higher-order expansion
ratios :math:`\xi_{31}` and :math:`\xi_{51}` that enter
:ref:`integrated rate <eq-integrated-rate>`.

Not every model function currently returns all quantities required by the
main workflow; see the status notes in :doc:`nuclear/models`.

.. toctree::
   :maxdepth: 1

   Nuclear models <nuclear/models>
   Nuclear radius <nuclear/radius>
   Fermi matrix elements <nuclear/fermi>
   Chiral and weak-magnetism corrections <nuclear/chiral>
