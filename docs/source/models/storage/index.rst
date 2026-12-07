Thermal storage
===============

The thermal storage models describe a store that takes heat from a fluid and
gives it back later. They differ in the store they represent and in whether
they follow its state over time, as the table below summarises.

.. list-table::
   :header-rows: 1
   :widths: 26 37 37

   * - Model
     - What it represents
     - What it needs
   * - :doc:`latent_isothermal`
     - A latent heat store at its melting temperature, seen by a fluid that
       evaporates or condenses in it, at one operating point
     - The temperature of the store, the pinch and the superheating or
       subcooling of the fluid
   * - :doc:`tes_lattice`
     - A module filled with a phase-change material and an aluminium lattice
       cast around tubes, followed over time during charge and discharge
     - The properties of the phase-change material, the geometry and the
       number of modules, a time step
   * - :doc:`isothermal_tank`
     - A perfectly mixed tank of liquid that fills or empties over time steps
     - The volume of the tank and its initial state

A latent heat store holds a phase-change material, which stores heat as it
melts and releases it as it solidifies, at an almost constant temperature. The
isothermal model treats such a store as an infinite source or sink of heat at
its melting temperature, which suits the design of a heat pump or of an
organic Rankine cycle around the store. The lattice model follows the
temperature of the material along the tubes and over time, and therefore
predicts how much heat a given store can take or deliver before the fluid
outlet temperature drifts. The isothermal tank cannot be imported in the
current version, as its page explains.

.. toctree::
   :maxdepth: 1

   latent_isothermal
   tes_lattice
   isothermal_tank
