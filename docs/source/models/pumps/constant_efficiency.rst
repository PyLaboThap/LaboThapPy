Constant isentropic efficiency
==============================

``PumpCstEff`` computes the outlet state of a pump and the power it absorbs
from a single parameter, its isentropic efficiency. Because this efficiency
does not change with the operating conditions, the model suits the first
design of a cycle, when the pump has not been chosen yet, or any study in which
the pump runs close to a known operating point.


Equations
---------

The model first computes the outlet state of an isentropic compression from the
inlet state to the outlet pressure, and then the actual outlet enthalpy from
the definition of the isentropic efficiency:

.. math::

   h_{ex,is} = h(P_{ex}, s_{su})

   h_{ex} = h_{su} + \frac{h_{ex,is} - h_{su}}{\eta_{is}}

   w = h_{ex} - h_{su}

   \dot W = \dot m \, w

where :math:`h_{su}` and :math:`s_{su}` are the specific enthalpy and the
specific entropy at the inlet, :math:`P_{ex}` the outlet pressure,
:math:`h_{ex,is}` the specific enthalpy at the end of an isentropic compression
to :math:`P_{ex}`, :math:`h_{ex}` the actual specific enthalpy at the outlet,
:math:`\eta_{is}` the isentropic efficiency, :math:`w` the specific work,
:math:`\dot m` the mass flow rate and :math:`\dot W` the power absorbed by the
pump. CoolProp computes the fluid properties.

Because a liquid is nearly incompressible, :math:`h_{ex,is} - h_{su}` is close
to :math:`(P_{ex} - P_{su})/\rho_{su}`, where :math:`P_{su}` and
:math:`\rho_{su}` are the pressure and the density at the inlet. The isentropic
efficiency of a pump fed with liquid is therefore close to its hydraulic
efficiency, which is the ratio of the hydraulic power
:math:`\dot m \, (P_{ex} - P_{su})/\rho_{su}` to the power absorbed.


Assumptions and range of validity
---------------------------------

- The pump operates in steady state.
- The isentropic efficiency is the same at all operating conditions.
- The pump exchanges no heat with the ambient, so all the power absorbed goes
  into the fluid.

The model applies to any pump and any fluid known to CoolProp. It does not
check that the fluid enters as liquid. Its results are only as reliable as the
efficiency chosen for the conditions studied.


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
     - mass flow rate; without it the model stops with the message
       "Convergence problem in pump model"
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
     - power absorbed by the pump, :math:`\dot W`
     - W
   * - ``W.w``
     - specific work, :math:`w`
     - J/kg


Example
-------

The following example pumps 0.2 kg/s of liquid R1233zd(E) from 1.5 bar and
293.15 K, which is 9.1 K below the saturation temperature, to 10 bar, with an
isentropic efficiency of 0.6:

.. code-block:: python

   from labothappy.component.pump.pump_csteff import PumpCstEff

   pp = PumpCstEff()
   pp.set_inputs(fluid="R1233zd(E)", P_su=1.5e5, T_su=293.15, P_ex=10e5, m_dot=0.2)
   pp.set_parameters(eta_is=0.6)
   pp.solve()

   pp.ex.T      # 293.82 K
   pp.W.W_dot   # 222 W

The file ``labothappy/component/examples/pump/pump_csteff_example.py`` gives
another script. Its inlet state, R1233zd(E) at 3.19 bar and 331.03 K, is
vapour 5.0 K above the saturation temperature, which the model accepts because
it does not check the phase of the fluid.


API
---

.. autoclass:: labothappy.component.pump.pump_csteff.PumpCstEff
