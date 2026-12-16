Atomic exchange correction
==========================

**Module:** ``helpers.electromagnetics.atomic_exchange``

.. module:: helpers.electromagnetics.atomic_exchange
   :no-index:
.. currentmodule:: helpers.electromagnetics.atomic_exchange

This module calculates the atomic-exchange correction from overlaps between
initial bound orbitals and outgoing-electron continuum wavefunctions. The
correction is applied as a multiplicative factor to the differential decay
rate when ``exchange_correction: true`` is set in the configuration. Following
Niţescu and Šimkovic :cite:`nitescu-2025`, the two channel amplitudes are

.. math::

   \begin{aligned}
   \mathcal{T}_{s}(E_e)
   &= -\sum_{(ns)'} \frac{
      \langle \psi'_{E_e s} \mid \psi_{ns} \rangle
   }{
      \langle \psi'_{ns} \mid \psi_{ns} \rangle
   }
   \frac{g'_{n,-1}(R)}{g'_{-1}(E_e,R)}, \\
   \mathcal{T}_{\bar p}(E_e)
   &= -\sum_{(n\bar p)'} \frac{
      \langle \psi'_{E_e \bar p} \mid \psi_{n\bar p} \rangle
   }{
      \langle \psi'_{n\bar p} \mid \psi_{n\bar p} \rangle
   }
   \frac{f'_{n,+1}(R)}{f'_{+1}(E_e,R)} .
   \end{aligned}

Here, the primed wavefunctions and radial components belong to the final
atom, while unprimed bound states belong to the initial atom. The sums run
over occupied orbitals, and :math:`R` is the nuclear radius. The code
evaluates these amplitudes on its kinetic-energy grid :math:`T`.

The main interface is :func:`exchange_interpolator`, which tabulates the
single-electron factor :math:`1+\eta(T)` and returns a cubic-spline
interpolator in log kinetic energy. The combined correction for electrons
with kinetic energies :math:`T_1` and :math:`T_2` is

.. math::

   (1+\eta(T_1))(1+\eta(T_2)).

The exchange correction :math:`\eta(T)` is constructed from the
:math:`s_{1/2}` and :math:`p_{1/2}` channel amplitudes returned by
:func:`exchange_amplitude`, weighted by their continuum densities at the
nuclear radius. DHFS supplies the bound orbitals and daughter-atom potential;
RADIAL calculates the continuum wavefunctions. The spline does not
extrapolate and raises ``ValueError`` when evaluated outside its tabulated
energy range.

.. rubric:: Functions

.. automodule:: helpers.electromagnetics.atomic_exchange
   :members:
   :member-order: bysource