BBKING
======

BBKING calculates phase-space factors and differential observables for
nuclear second-order weak processes. Version ``0.1.0a1`` is an alpha release
whose end-to-end calculation pipeline is focused on
:math:`2\nu\beta^-\beta^-` decay.

.. warning::

   The end-to-end workflow supports only the ``2nbb`` interaction channel.
   Other interaction labels and some configuration options are accepted by
   validation but are not implemented as complete calculation pathways.
   Chiral and weak-magnetism corrections are available for the supported
   energy-spectrum calculation, but not for angular observables.

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   quickstart
   configuration
   physics
   development
   api
   references