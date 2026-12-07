Model library
=============

The model library contains the component models, the cycle solvers, the
correlations and the sizing routines of LaboThApPy. The table below lists the
component models by family, and each linked model has a page that gives its
equations, assumptions, inputs, parameters and sources. The page
:doc:`../user_guide/concepts` explains how the models are used.


Components
----------

.. list-table::
   :header-rows: 1
   :widths: 55 45

   * - Model
     - Class
   * - **Compressors**
     -
   * - :doc:`Constant isentropic efficiency <compressors/constant_efficiency>`
     - ``CompressorCstEff``
   * - :doc:`Semi-empirical <compressors/semi_empirical>`
     - ``CompressorSE``
   * - :doc:`Radial compressor, mean line <compressors/radial_mean_line>`
     - ``CompressorRadialMeanLine``
   * - **Expanders and turbines**
     -
   * - :doc:`Constant isentropic efficiency <expanders/constant_efficiency>`
     - ``ExpanderCstEff``
   * - :doc:`Semi-empirical <expanders/semi_empirical>`
     - ``ExpanderSE``
   * - :doc:`Axial turbine, mean line <expanders/axial_turbine_mean_line>`
     - ``AxialTurbineMeanLine``
   * - :doc:`Ejector, constant efficiencies <expanders/ejector>`
     - ``EjectorCstEff``
   * - **Pumps**
     -
   * - :doc:`Constant isentropic efficiency <pumps/constant_efficiency>`
     - ``PumpCstEff``
   * - :doc:`Characteristic curves scaled by similarity <pumps/curve_similarity>`
     - ``PumpCurveSimilarity``
   * - **Heat exchangers**
     -
   * - :doc:`Constant effectiveness <../documentation/component/heat_exchanger/heat_exchanger_models/hex_csteff>`
     - ``HexCstEff``
   * - :doc:`Constant effectiveness, discretised <../documentation/component/heat_exchanger/heat_exchanger_models/hex_csteff_disc>`
     - ``HexCstEffDisc``
   * - :doc:`Constant pinch <../documentation/component/heat_exchanger/heat_exchanger_models/hex_cstpinch>`
     - ``HexCstPinch``
   * - :doc:`ε-NTU <../documentation/component/heat_exchanger/heat_exchanger_models/hex_eNTU>`
     - ``HexeNTU``
   * - :doc:`Moving boundary, charge-sensitive <../documentation/component/heat_exchanger/heat_exchanger_models/hex_MB_charge_sensitive>`
     - ``HexMBChargeSensitive``
   * - :doc:`Cross-flow finned tubes, finite volumes <../documentation/component/heat_exchanger/heat_exchanger_models/hex_crossflowfintube_finitevolume>`
     - ``HexCrossFlowTubeAndFinsFiniteVolume``
   * - :doc:`Thermosyphon <../documentation/component/heat_exchanger/heat_exchanger_models/hex_thermosyphon>`
     - ``HexThermosyphon``
   * - **Valves**
     -
   * - :doc:`Isenthalpic expansion <valves/isenthalpic>`
     - ``ValveIsenthalpic``
   * - **Tanks and separators**
     -
   * - :doc:`Mixer <tanks/mixer>`
     - ``TankMixer``
   * - :doc:`Splitter <tanks/splitter>`
     - ``TankSpliter``
   * - :doc:`Liquid-vapour separator <tanks/liquid_vapour_separator>`
     - ``TankLVSeparator``
   * - :doc:`Drum separator <tanks/drum_separator>`
     - ``DrumSeparator``
   * - :doc:`Oil separator <tanks/oil_separator>`
     - ``OilSeparator``
   * - **Pipes**
     -
   * - :doc:`Straight pipe <pipes/straight_pipe>`
     - ``StraightPipe``
   * - :doc:`Curved elbow <pipes/curved_elbow>`
     - ``CurvedElbow``
   * - **Thermal storage**
     -
   * - :doc:`Latent storage, isothermal, constant pinch <storage/latent_isothermal>`
     - ``StorageLatentIsothermalCstePinch``
   * - :doc:`Phase-change material in a tube lattice <storage/tes_lattice>`
     - ``TES_lattice``
   * - :doc:`Isothermal tank <storage/isothermal_tank>`
     - ``TankIsothermal``
   * - **Solar collectors**
     -
   * - :doc:`Parabolic trough collector <solar/parabolic_trough>`
     - ``PTCollector``

The pages of the heat exchangers still follow an earlier layout. They will be
rewritten on the template of the other pages once the current revision of the
heat exchanger models and their correlations is merged.


Cycles
------

Two solvers, ``IterativeCircuit`` and ``CircuitFPI``, assemble components into
a cycle and solve it, as described in :ref:`cycles`. The folder
``labothappy/machine/examples/`` contains worked examples of organic Rankine
cycles and heat pumps built with both solvers.


.. _correlations-and-sizing:

Correlations and sizing
-----------------------

The detailed models rely on correlations, which are empirical relations for
quantities such as heat transfer coefficients, pressure drops and losses. The
folder ``labothappy/correlations/`` groups them by phenomenon:

- convective heat transfer in pipes, plates, shell-and-tube and printed-circuit
  heat exchangers, tube banks and fins;
- pressure drop in the same geometries, and local pressure losses;
- void fraction, which is the share of the flow cross-section occupied by
  vapour in a two-phase flow;
- properties of supercritical and two-phase fluids;
- relations for heat exchangers, such as ε-NTU relations and the correction
  factor of the logarithmic mean temperature difference, and heat transfer
  coefficients of heat pipes;
- loss models of radial and axial turbomachines;
- heat absorption and heat losses of solar collectors.

Sizing routines, in ``labothappy/sizing/``, determine the geometry of a
component from the performance it must reach, before the component is
simulated. They cover shell-and-tube, printed-circuit and heat-pipe heat
exchangers, compressors, pumps and turbines, and thermal storage. Each
correlation and each routine is documented in its source file, together with
its reference.


Pages by family
---------------

.. toctree::
   :maxdepth: 1

   compressors/index
   expanders/index
   pumps/index
   ../documentation/component/heat_exchanger/heat_exchanger_doc
   valves/index
   tanks/index
   pipes/index
   storage/index
   solar/index
   ../documentation/connector/connector_doc
