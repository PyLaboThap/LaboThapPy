Expanders and turbines
======================

The expander models compute the state of a fluid after its expansion and the
power that this expansion produces. The family contains volumetric expanders,
such as scroll and screw expanders, and turbines, which the library also
classes as expanders. It also contains an ejector, a device without moving
parts that uses the expansion of one stream to draw in and compress a second
stream. The models differ in the physics they represent and in the data they
need, as the table below summarises.

.. list-table::
   :header-rows: 1
   :widths: 26 37 37

   * - Model
     - What it represents
     - What it needs
   * - :doc:`constant_efficiency`
     - Any expander or turbine, through one isentropic efficiency
     - The isentropic efficiency
   * - :doc:`semi_empirical`
     - Volumetric expanders (scroll, screw), with their heat transfers,
       internal leakage, built-in volume ratio and mechanical losses
     - About ten parameters, fitted on measurements of the expander
   * - :doc:`axial_turbine_mean_line`
     - Multi-stage axial turbines, row by row, from velocity triangles at the
       mean radius and the loss model of Aungier
     - The geometry of every blade row (height, chord, pitch, throat, blade
       angles, thicknesses), the mean radius, the rotational speed and the
       mass flow rate
   * - :doc:`ejector`
     - Two-phase ejectors, through constant efficiencies of their nozzles,
       mixing section and diffuser
     - Four efficiencies and a pressure recovery coefficient

The constant-efficiency model suits the first design of a cycle, when the
expander is not yet chosen. The semi-empirical model reproduces the behaviour
of an existing volumetric expander once its parameters have been fitted,
including at part load, where its efficiency departs from its nominal value.
The mean-line model predicts the performance of an axial turbine from its
geometry, before any measurement exists. The ejector model sizes the flow
sections of an ejector for given inlet states and flow rates, and computes the
outlet pressure that the ejector reaches.

.. toctree::
   :maxdepth: 1

   constant_efficiency
   semi_empirical
   axial_turbine_mean_line
   ejector
