Compressors
===========

The compressor models compute the outlet state of a compressor and the power
it absorbs, from its inlet state and its outlet pressure. They differ in the
physics they represent and in the data they need, as the table below
summarises.

.. list-table::
   :header-rows: 1
   :widths: 26 37 37

   * - Model
     - What it represents
     - What it needs
   * - :doc:`constant_efficiency`
     - Any compressor, through one isentropic efficiency
     - The isentropic efficiency
   * - :doc:`semi_empirical`
     - Volumetric compressors (scroll, screw), with their heat transfers,
       internal leakage, built-in volume ratio and mechanical losses
     - About ten parameters, fitted on measurements of the compressor
   * - :doc:`radial_mean_line`
     - Centrifugal compressor stages (impeller, vaneless space, vaned
       diffuser), from velocity triangles at the mean radius and empirical
       loss correlations
     - The geometry of the impeller and the diffuser (about twenty radii,
       heights, angles and clearances), the rotational speed and the mass
       flow rate

The constant-efficiency model suits the first design of a cycle, when the
compressor is not yet chosen. The semi-empirical model reproduces the
behaviour of an existing volumetric compressor once its parameters have been
fitted, including at part load, where its efficiency departs from its nominal
value. The mean-line model predicts the performance of a centrifugal
compressor from its geometry, before any measurement exists.

.. toctree::
   :maxdepth: 1

   constant_efficiency
   semi_empirical
   radial_mean_line
