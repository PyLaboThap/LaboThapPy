Constant isentropic efficiency
==============================

``ExpanderCstEff`` computes the outlet state of an expander and the power it
produces from a single parameter, its isentropic efficiency. Because this
efficiency does not change with the operating conditions, the model suits the
first design of a cycle, when the expander or the turbine has not been chosen
yet, or any study in which the machine runs close to a known operating point.


Equations
---------

The model first computes the outlet state of an isentropic expansion from the
inlet state to the outlet pressure:

.. math::

   h_{ex,is} = h(P_{ex}, s_{su})

where :math:`s_{su}` is the specific entropy at the inlet, :math:`P_{ex}` the
outlet pressure and :math:`h_{ex,is}` the specific enthalpy at the end of an
isentropic expansion to :math:`P_{ex}`. The actual outlet enthalpy follows from
the definition of the isentropic efficiency of an expander, which is the ratio
of the actual enthalpy drop to the isentropic one, and the power produced
follows from the enthalpy drop:

.. math::

   h_{ex} = h_{su} - \eta_{is} \, (h_{su} - h_{ex,is})

   \dot W = \dot m \, (h_{su} - h_{ex})

where :math:`h_{su}` is the specific enthalpy at the inlet, :math:`h_{ex}` the
actual specific enthalpy at the outlet, :math:`\eta_{is}` the isentropic
efficiency, :math:`\dot m` the mass flow rate and :math:`\dot W` the power
produced by the expander. CoolProp computes the fluid properties.


Assumptions and range of validity
---------------------------------

- The expander operates in steady state.
- The isentropic efficiency is the same at all operating conditions.
- The expander exchanges no heat with the ambient, so all the enthalpy drop of
  the fluid becomes power.

The model applies to any type of expander or turbine and to any fluid known to
CoolProp. It checks neither the phase of the fluid nor the value of the
efficiency, so the outlet may lie in the two-phase region, as happens when a
wet fluid expands. Its results are only as reliable as the efficiency chosen
for the conditions studied.


Inputs, parameters and outputs
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 58 20

   * - Name
     - Meaning
     - Unit
   * - **Inputs**
     -
     -
   * - ``fluid``
     - working fluid, by its CoolProp name
     - –
   * - ``P_su``
     - inlet pressure
     - Pa
   * - ``T_su`` or ``h_su``
     - inlet temperature, or inlet specific enthalpy
     - K or J/kg
   * - ``P_ex``
     - outlet pressure
     - Pa
   * - ``m_dot``
     - mass flow rate
     - kg/s
   * - **Parameters**
     -
     -
   * - ``eta_is``
     - isentropic efficiency, :math:`\eta_{is}`
     - –
   * - **Outputs**
     -
     -
   * - ``ex``
     - outlet state (``ex.T``, ``ex.h``, ``ex.s`` ...)
     - SI
   * - ``W.W_dot``
     - power produced by the expander, :math:`\dot W`
     - W


Example
-------

The following example expands R134a from 9.55 bar and 374.2 K to 2.94 bar,
with a mass flow rate of 0.1 kg/s and an isentropic efficiency of 0.8:

.. code-block:: python

   from labothappy.component.expander.expander_csteff import ExpanderCstEff

   exp = ExpanderCstEff()
   exp.set_inputs(fluid="R134a", P_su=9.55e5, T_su=374.2, P_ex=2.94e5, m_dot=0.1)
   exp.set_parameters(eta_is=0.8)
   exp.solve()

   exp.ex.T      # 340.4 K
   exp.W.W_dot   # 2547 W

The file ``labothappy/component/examples/expander/expander_csteff_example.py``
gives a complete script, with a second case on carbon dioxide.


API
---

.. autoclass:: labothappy.component.expander.expander_csteff.ExpanderCstEff
