Liquid-vapour separator
=======================

``TankLVSeparator`` separates a two-phase stream into a stream of saturated
liquid and a stream of saturated vapour, as the flash tank of a refrigeration
cycle does after an expansion valve. The vapour quality of the inlet, which is
the mass fraction of vapour in the mixture, sets the flow rate of each outlet.


Equations
---------

When the inlet is two-phase, the liquid and the vapour leave at saturation, at
the inlet pressure:

.. math::

   \dot m_v = x_{su} \, \dot m_{su}

   \dot m_l = (1 - x_{su}) \, \dot m_{su}

   h_v = h(P_{su}, x = 1)

   h_l = h(P_{su}, x = 0)

   P_v = P_l = P_{su}

where :math:`x_{su}` is the vapour quality at the inlet, :math:`\dot m_{su}`
and :math:`P_{su}` the mass flow rate and the pressure at the inlet,
:math:`\dot m_v`, :math:`h_v` and :math:`P_v` the mass flow rate, the specific
enthalpy and the pressure of the vapour outlet, and :math:`\dot m_l`,
:math:`h_l` and :math:`P_l` those of the liquid outlet. Because the vapour
quality is :math:`x_{su} = (h_{su} - h_l)/(h_v - h_l)`, where :math:`h_{su}` is
the specific enthalpy at the inlet, the two outlets conserve both mass and
energy. CoolProp computes the saturation states.

When the inlet is single-phase, the whole flow leaves through one outlet. It
leaves through the vapour outlet if the inlet temperature exceeds the
saturation temperature at the inlet pressure, and through the liquid outlet
otherwise. The outlet enthalpies remain those of saturated vapour and saturated
liquid. When the inlet temperature exceeds the critical temperature at a
pressure below the critical pressure, the whole flow leaves through the liquid
outlet in the inlet state.


Assumptions and range of validity
---------------------------------

- The separator operates in steady state and stores no fluid.
- It exchanges no heat and no work, and causes no pressure drop.
- The separation is perfect, so the vapour carries no liquid and the liquid
  no vapour.

The model is valid for a two-phase inlet below the critical pressure.

.. warning::

   For a single-phase inlet, the model does not conserve energy, because the
   outlet leaves at saturation whatever the inlet state. With 0.5 kg/s of
   R1233zd(E) at 2 bar, liquid entering at 300 K, 10.8 K below the saturation
   temperature, leaves with 6.65 kW more than it brought in; vapour entering at
   330 K, 19.2 K above the saturation temperature, leaves with 8.34 kW less.
   Above the critical pressure, the model stops with a CoolProp error, because
   it computes the saturation temperature at the inlet pressure before it tests
   for a supercritical inlet.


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
   * - ``x_su``, ``T_su`` or ``h_su``
     - inlet vapour quality, temperature or specific enthalpy
     - –, K or J/kg
   * - ``m_dot``
     - inlet mass flow rate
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
   * - ``ex_l``
     - state and mass flow rate of the liquid outlet
     - SI
   * - ``ex_v``
     - state and mass flow rate of the vapour outlet
     - SI


Example
-------

The following example separates 0.5 kg/s of R1233zd(E) at 2 bar and a vapour
quality of 0.3:

.. code-block:: python

   from labothappy.component.tank.tank_LV_separator import TankLVSeparator

   sep = TankLVSeparator()
   sep.set_inputs(fluid="R1233zd(E)", P_su=2e5, x_su=0.3, m_dot=0.5)
   sep.solve()

   sep.ex_l.m_dot   # 0.35 kg/s
   sep.ex_v.m_dot   # 0.15 kg/s
   sep.ex_l.T       # 310.83 K, the saturation temperature at 2 bar

The file ``labothappy/component/examples/tank/tank_LV_separator_example.py``
gives another script.


API
---

.. autoclass:: labothappy.component.tank.tank_LV_separator.TankLVSeparator
