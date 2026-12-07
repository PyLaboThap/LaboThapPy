Solar collectors
================

The solar collector models compute the heat that a collector gives to the
fluid that flows through it, from the direct normal irradiance, which is the
solar power received per unit area by a surface facing the sun, and from the
inlet state of the fluid. The library contains one model at present.

.. list-table::
   :header-rows: 1
   :widths: 26 37 37

   * - Model
     - What it represents
     - What it needs
   * - :doc:`parabolic_trough`
     - A parabolic trough collector, discretised along its receiver tube
     - A collector efficiency as a function of the irradiance and of the
       temperature difference between the fluid and the ambient, and the
       dimensions of the collector

.. toctree::
   :maxdepth: 1

   parabolic_trough
