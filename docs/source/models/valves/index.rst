Valves
======

The valve model computes the outlet state of a valve from its inlet state and
its outlet pressure. The library contains one valve model at present.

.. list-table::
   :header-rows: 1
   :widths: 26 37 37

   * - Model
     - What it represents
     - What it needs
   * - :doc:`isenthalpic`
     - An expansion valve, or any throttling device, without heat exchange
     - The outlet pressure

.. toctree::
   :maxdepth: 1

   isenthalpic
