Constant isentropic efficiency
==============================

``CompressorCstEff`` computes the outlet state of a compressor and the power it
absorbs from a single parameter, its isentropic efficiency. Because this
efficiency does not change with the operating conditions, the model suits the
first design of a cycle, when the compressor has not been chosen yet, or any
study in which the compressor runs close to a known operating point.


Equations
---------

The model first computes the outlet state of an isentropic compression from
the inlet state to the outlet pressure, and then the actual outlet enthalpy
from the definition of the isentropic efficiency:

.. math::

   h_{ex,is} = h(P_{ex}, s_{su}), \qquad
   h_{ex} = h_{su} + \frac{h_{ex,is} - h_{su}}{\eta_{is}}, \qquad
   \dot W = \dot m \, (h_{ex} - h_{su}),

where :math:`h_{su}` and :math:`s_{su}` are the specific enthalpy and the
specific entropy at the inlet, :math:`P_{ex}` the outlet pressure,
:math:`h_{ex,is}` the specific enthalpy at the end of an isentropic
compression to :math:`P_{ex}`, :math:`h_{ex}` the actual specific enthalpy at
the outlet, :math:`\eta_{is}` the isentropic efficiency, :math:`\dot m` the mass
flow rate and :math:`\dot W` the power absorbed by the compressor. CoolProp
computes the fluid properties.


Assumptions and range of validity
---------------------------------

- The compressor operates in steady state.
- The isentropic efficiency is the same at all operating conditions.
- The compressor exchanges no heat with the ambient, so all the power absorbed
  goes into the fluid.

The model applies to any type of compressor and any fluid known to CoolProp,
provided that the fluid enters as vapour. Its results are only as reliable as
the efficiency chosen for the conditions studied.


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
     - power absorbed by the compressor, :math:`\dot W`
     - W


Example
-------

The following example compresses R1233zd(E) from 3.19 bar and 331 K to
6.06 bar, with a mass flow rate of 0.1 kg/s and an isentropic efficiency of
0.8:

.. code-block:: python

   from labothappy.component.compressor.compressor_csteff import CompressorCstEff

   cp = CompressorCstEff()
   cp.set_inputs(fluid="R1233ZDE", P_su=3.19e5, T_su=331.0, P_ex=6.06e5, m_dot=0.1)
   cp.set_parameters(eta_is=0.8)
   cp.solve()

   cp.ex.T      # 354.3 K
   cp.W.W_dot   # 1537 W

:doc:`../../tutorials/01_first_component` uses this model step by step, and
the file ``labothappy/component/examples/compressor/compressor_csteff_example.py``
gives a complete script.


API
---

.. autoclass:: labothappy.component.compressor.compressor_csteff.CompressorCstEff
