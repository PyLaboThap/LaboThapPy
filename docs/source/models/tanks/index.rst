Tanks and separators
====================

The tank models join, divide or separate streams of fluid without exchanging
heat or work. The mixer, the splitter and the liquid-vapour separator compute
their outlet states from mass and energy balances. The drum and the oil
separators predict the share of the oil droplets carried by a gas that a
separator removes, and they compute no outlet state.

.. list-table::
   :header-rows: 1
   :widths: 26 37 37

   * - Model
     - What it represents
     - What it needs
   * - :doc:`mixer`
     - Several streams of one fluid mixed into one stream
     - The state and the flow rate of each inlet
   * - :doc:`splitter`
     - One stream divided into several streams in the same state
     - The share of the flow rate sent to each outlet
   * - :doc:`liquid_vapour_separator`
     - A vessel that separates a two-phase stream into saturated liquid and
       saturated vapour
     - The inlet state
   * - :doc:`drum_separator`
     - A vertical drum in which oil droplets settle out of a gas by gravity
     - The diameters of the drum and of its inlet pipe, and the properties of
       the oil
   * - :doc:`oil_separator`
     - A cyclone in which the centrifugal force drives oil droplets out of a
       gas
     - The geometry of the cyclone and the properties of the oil

The first three models serve as junctions and phase separators in cycle models.
The two oil separators serve to size a separator, or to estimate how much oil
leaves a compressor circuit with the gas.

.. toctree::
   :maxdepth: 1

   mixer
   splitter
   liquid_vapour_separator
   drum_separator
   oil_separator
