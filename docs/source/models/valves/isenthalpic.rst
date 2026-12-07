Isenthalpic expansion
=====================

``ValveIsenthalpic`` computes the outlet state of an expansion valve, such as
the valve that lowers the pressure of the refrigerant between the condenser and
the evaporator of a heat pump. Because the valve exchanges neither heat nor
work, and the change in kinetic energy across it is negligible, the specific
enthalpy of the fluid does not change through the valve. The outlet pressure is
therefore the only quantity the model needs besides the inlet state.


Equations
---------

The outlet state follows from the outlet pressure and the inlet enthalpy:

.. math::

   h_{ex} = h_{su}

   T_{ex} = T(P_{ex}, h_{ex})

   \dot m_{ex} = \dot m_{su}

where :math:`h_{su}` and :math:`h_{ex}` are the specific enthalpies at the
inlet and the outlet, :math:`P_{ex}` the outlet pressure, :math:`T_{ex}` the
outlet temperature, and :math:`\dot m_{su}` and :math:`\dot m_{ex}` the mass
flow rates at the inlet and the outlet. CoolProp computes the outlet state, and
the vapour quality when the fluid leaves the valve as a two-phase mixture.


Assumptions and range of validity
---------------------------------

- The valve operates in steady state.
- The valve exchanges no heat with the ambient and no work.
- The change in kinetic energy between inlet and outlet is negligible.

The model applies to any fluid known to CoolProp. It does not compute the flow
rate that passes through the valve for a given opening, and it does not check
that the outlet pressure is below the inlet pressure.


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
     - mass flow rate (optional; passed to the outlet)
     - kg/s
   * - **Parameters**
     -
     -
   * - none
     -
     -
   * - **Outputs**
     -
     -
   * - ``ex``
     - outlet state (``ex.T``, ``ex.h``, ``ex.x`` ...)
     - SI


Example
-------

The following example expands liquid R1233zd(E) from 10 bar and 353.15 K, which
is 18.1 K below the saturation temperature, to 1.5 bar:

.. code-block:: python

   from labothappy.component.valve.valve_isenthalpic import ValveIsenthalpic

   valve = ValveIsenthalpic()
   valve.set_inputs(fluid="R1233zd(E)", P_su=10e5, T_su=353.15, P_ex=1.5e5, m_dot=0.2)
   valve.solve()

   valve.ex.T   # 302.25 K, the saturation temperature at 1.5 bar
   valve.ex.x   # 0.344, the vapour quality at the outlet

The file ``labothappy/component/examples/valve/valve_isenthalpic_example.py``
gives another script.


API
---

.. autoclass:: labothappy.component.valve.valve_isenthalpic.ValveIsenthalpic
