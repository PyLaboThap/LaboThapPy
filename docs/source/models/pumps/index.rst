Pumps
=====

The pump models compute the outlet state of a pump and the power it absorbs,
from its inlet state. They differ in what they take as known and in the data
they need, as the table below summarises.

.. list-table::
   :header-rows: 1
   :widths: 26 37 37

   * - Model
     - What it represents
     - What it needs
   * - :doc:`constant_efficiency`
     - Any pump, through one isentropic efficiency
     - The isentropic efficiency and the outlet pressure
   * - :doc:`curve_similarity`
     - A centrifugal pump at any rotational speed, from its characteristic
       curves at one speed
     - The head, efficiency and NPSH curves given by the manufacturer at the
       rated speed

The constant-efficiency model suits the first design of a cycle, when the pump
is not yet chosen. The curve model represents a pump that has been chosen.
Because it relates the flow rate, the pressure rise and the rotational speed of
that pump, it gives the flow rate the pump delivers against a given pressure
rise, or the speed at which it delivers a given flow rate.

.. toctree::
   :maxdepth: 1

   constant_efficiency
   curve_similarity
