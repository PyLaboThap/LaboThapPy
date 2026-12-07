Concepts
========

LaboThApPy describes a thermodynamic system with three kinds of objects.
Components represent the pieces of equipment, connectors carry the fluid
streams, heat and work between components, and circuits assemble components
into a cycle and solve it. This page describes each kind of object; the
:doc:`../models/index` describes the individual models.


Components
----------

A component is a Python object that represents one piece of equipment, such as
a compressor, a heat exchanger or a valve. All component models derive from the
same base class, ``BaseComponent``, and are therefore used through the same
sequence of calls:

1. the component is created, for instance with ``cp = CompressorCstEff()``;
2. its inputs, which are the inlet state and the boundary conditions, are set
   with ``set_inputs``, for instance
   ``cp.set_inputs(P_su=3.19e5, T_su=331.0, P_ex=6.06e5, fluid="R1233ZDE", m_dot=0.1)``;
3. its parameters, which are the numbers that characterise the machine, are set
   with ``set_parameters``, for instance ``cp.set_parameters(eta_is=0.8)``; some
   models also need initial guesses for their internal iterations, which are
   given with ``set_guesses``;
4. the model is solved with ``cp.solve()``, and its results are read on the
   outlet connectors (``cp.ex.T``, ``cp.W.W_dot``), printed with
   ``cp.print_results()``, or plotted in a temperature-entropy diagram with
   ``cp.plot_Ts()``.

Each model declares the inputs and parameters it requires through
``get_required_inputs()`` and ``get_required_parameters()``, and checks them
before it solves. Three attributes report the status of a component:
``calculable`` is true when all inputs are set, ``parametrized`` when all
parameters are set, and ``solved`` when the last call to ``solve()`` succeeded.

.. note::

   Some models report a failed calculation only through the attribute
   ``solved``, without raising an error. Scripts should therefore check this
   attribute after each call to ``solve()``.


Connectors
----------

Components exchange fluid, heat and work through connectors, of which the
library defines four types.

``MassConnector``
   A fluid stream, described by its fluid, its mass flow rate and its
   thermodynamic state. Two independent properties, such as the pressure and
   the temperature, or the pressure and the specific enthalpy, define the
   state; the connector then computes the other properties with CoolProp.
``HeatConnector``
   A heat flow rate, for instance the heat that a component loses to the
   ambient.
``WorkConnector``
   The mechanical power on a shaft and its rotational speed.
``HAConnector``
   A stream of humid air.

The connectors of a component are named after their position in the flow, with
the same convention in every model:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Name
     - Position
   * - ``su``, ``ex``
     - supply (inlet) and exhaust (outlet) of a component with one stream
   * - ``su_H``, ``ex_H``, ``su_C``, ``ex_C``
     - inlets and outlets of the hot side and the cold side of a heat exchanger
   * - ``su_1``, ``su_2``, ``ex_1``, ``ex_2``
     - inlets or outlets of a mixer, a splitter or a separator
   * - ``W``
     - shaft of a machine
   * - ``Q``, ``Q_amb``
     - heat flow, and heat lost to the ambient

The names of the inputs are formed from these connector names. ``T_su`` is
the inlet temperature, ``P_ex`` the outlet pressure and ``m_dot_H`` the mass
flow rate on the hot side. Setting ``T_su`` with ``set_inputs`` is therefore
equivalent to setting the temperature of the connector ``su``, and the second
form is the one used when components are chained in a cycle.


Units and fluids
----------------

All quantities are expressed in SI units: pressures in Pa, temperatures in K,
specific enthalpies in J/kg, specific entropies in J/(kg K), mass flow rates in
kg/s and powers in W. Fluids are identified by their names in CoolProp
:footcite:p:`bell2014coolprop`, the library that computes their properties, for
instance ``"Water"``, ``"R1233ZDE"``, ``"R245fa"`` or ``"CO2"``.


.. _cycles:

Cycles
------

A circuit contains the components of a cycle, the links between them, and the
external streams that supply heat to the cycle or remove heat from it. Every
circuit is built in the same order, as the following excerpt of the organic
Rankine cycle (ORC) example in
``labothappy/machine/examples/ORC/it_orc_example.py`` shows:

.. code-block:: python

   from labothappy.machine.circuit_it import IterativeCircuit

   orc = IterativeCircuit("R1233ZDE")

   # Components, each with its parameters already set
   orc.add_component(pump, "Pump")
   orc.add_component(evaporator, "Evaporator")
   orc.add_component(expander, "Expander")
   orc.add_component(condenser, "Condenser")

   # Links from the outlet connector of a component to the inlet of the next
   orc.link_components("Pump", "m-ex", "Evaporator", "m-su_C")
   orc.link_components("Evaporator", "m-ex_C", "Expander", "m-su")
   orc.link_components("Expander", "m-ex", "Condenser", "m-su_H")
   orc.link_components("Condenser", "m-ex_H", "Pump", "m-su")

   # External streams: here the hot water that heats the evaporator
   orc.add_source("EV_Water", hot_water, orc.components["Evaporator"], "m-su_H")
   orc.set_source_properties(T=hot_water.T, P=hot_water.p, m_dot=hot_water.m_dot,
                             fluid="Water", target="Evaporator:su_H")

   # Initial guesses, iteration variables and residuals, then the solution
   orc.set_cycle_guess(target="Pump:su", m_dot=0.1, h=h_guess, p=P_low)
   orc.set_iteration_variable(target="Expander:ex", variable="p", guess=P_low)
   orc.set_residual_variable(target="Pump:su-p", tolerance=1e-3)
   orc.solve()

Because the outlet of the last component feeds the inlet of the first, the
states around a cycle are not known at the start of the calculation. The
solver therefore starts from guessed values of some states, called iteration
variables, such as the pressure at the outlet of the expander. It computes all
components in turn and compares the states it obtains with the guesses; the
differences between them, called residuals, are then driven to zero by
adjusting the iteration variables. The library provides two solvers that
follow this principle.

``IterativeCircuit`` (``labothappy/machine/circuit_it.py``)
   computes the components in order and adjusts the iteration variables with a
   root-finding algorithm, by default ``fsolve`` from SciPy.
``CircuitFPI`` (``labothappy/machine/circuit_fpi.py``)
   repeats the passes around the cycle and replaces the guesses with the
   computed states after each pass, a method called fixed-point iteration. It
   accelerates convergence with methods such as those of Wegstein or Anderson.

The examples in ``labothappy/machine/examples/`` build organic Rankine cycles
and heat pumps with both solvers.


Choosing the fidelity of a model
--------------------------------

Most components are available in several models, which differ in the detail of
the physics they represent and in the data they require; this level of detail
is called the fidelity of the model. A scroll expander, for instance, can be
described by a constant isentropic efficiency, which requires a single
parameter, or by a semi-empirical model, which combines physical equations for
the heat transfers, the internal leakage and the mechanical losses with
parameters fitted on measurements :footcite:p:`lemort2009scroll`. In the same
way, a heat exchanger can be described by a constant effectiveness; by a
constant pinch, which is the minimum temperature difference between the two
fluids; by an ε-NTU relation, which gives the effectiveness as a function of
the number of transfer units; or by a moving-boundary model, which divides the
exchanger into zones of liquid, two-phase flow and vapour and computes the heat
transfer in each zone :footcite:p:`bell2015movingboundary`.

Since all models of a component share its connectors and its sequence of
calls, a cycle can first be built with simple models in order to check its
architecture. The components that matter most for the question under study can
then be replaced by detailed models, without any change to the rest of the
cycle.


.. rubric:: References

.. footbibliography::
