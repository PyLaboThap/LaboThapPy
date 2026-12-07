Semi-empirical model
====================

``CompressorSE`` describes a volumetric compressor, such as a scroll or a screw
compressor, by the physical processes that degrade its performance: heat
transfers between the fluid and the machine, internal leakage, a built-in
volume ratio that rarely matches the pressure ratio imposed by the cycle, a
pressure drop at the discharge, and mechanical losses. Each process depends on
one or two parameters, which are fitted on measurements of the compressor
:footcite:p:`lemort2008thesis`. Once fitted, the model reproduces the
performance of the compressor over the range of conditions covered by the
measurements, including at part load, where a constant efficiency would no
longer hold.


Equations
---------

The model follows the fluid through a sequence of fictitious processes, from
the supply state (su) to the exhaust state (ex). A single isothermal wall at
temperature :math:`T_w` represents the metal mass of the compressor. This wall
receives the mechanical losses and exchanges heat with the fluid and with the
ambient.

Heating at the supply
~~~~~~~~~~~~~~~~~~~~~

The fluid is first heated by the wall (from state su to state su1), through a
heat exchanger whose conductance varies with the mass flow rate:

.. math::

   \dot Q_{su} = \varepsilon_{su} \, \dot m \, c_{p,su} \, (T_w - T_{su})

   \varepsilon_{su} = 1 - \exp\left(-\frac{AU_{su}}{\dot m \, c_{p,su}}\right),
   \qquad
   AU_{su} = AU_{su,n} \left(\frac{\dot m}{\dot m_n}\right)^{0.8}

   h_{su1} = h_{su} + \frac{\dot Q_{su}}{\dot m}

where :math:`\dot Q_{su}` is the heat flow rate from the wall to the fluid,
:math:`\varepsilon_{su}` the effectiveness of this exchange, :math:`\dot m`
the mass flow rate, :math:`c_{p,su}` the specific heat capacity of the fluid at
the supply, and :math:`AU_{su,n}` the heat transfer conductance at the nominal
mass flow rate :math:`\dot m_n`. The exponent 0.8 expresses how a convective
heat transfer coefficient grows with the flow rate.

Internal leakage
~~~~~~~~~~~~~~~~

Part of the compressed gas flows back from the discharge chamber (state ex2)
to the suction chamber through an equivalent nozzle of area
:math:`A_{leak}`:

.. math::

   \dot m_{leak} = A_{leak} \, \rho_{thr} \, C_{thr}

   C_{thr} = \sqrt{2 \, (h_{ex2} - h_{thr})}

where the throat state (thr) results from an isentropic expansion of the
discharge gas down to the larger of the supply pressure :math:`P_{su1}` and the
critical pressure
:math:`P_{ex2} \left(2/(\gamma+1)\right)^{\gamma/(\gamma-1)}`, at which the
flow chokes. In these expressions, :math:`\rho_{thr}` is the density at the
throat, :math:`C_{thr}` the velocity there, limited to 300 m/s, and
:math:`\gamma` the ratio of the specific heat capacities of the gas.

Suction
~~~~~~~

The leakage mixes with the supply flow (state su2), and the compressor
displaces its swept volume :math:`V_s` at each revolution:

.. math::

   \dot m_{in} = \dot m + \dot m_{leak} = \rho_{su2} \, V_s \, \frac{N_{rot}}{60}

   h_{su2} = \frac{\dot m \, h_{su1} + \dot m_{leak} \, h_{ex2}}{\dot m_{in}}

where :math:`\dot m_{in}` is the mass flow rate drawn into the compression
chambers, :math:`\rho_{su2}` the density of the mixture and :math:`N_{rot}`
the rotational speed in rpm.

Internal compression
~~~~~~~~~~~~~~~~~~~~

The gas is compressed isentropically until its volume has decreased by the
built-in volume ratio :math:`r_{v,in}`, and then at constant volume, when the
chamber opens to the discharge, until it reaches the pressure
:math:`P_{ex2}` of the discharge chamber:

.. math::

   \rho_{in} = r_{v,in} \, \rho_{su2}, \qquad s_{in} = s_{su2}

   w_{in} = (h_{in} - h_{su2}) + \frac{P_{ex2} - P_{in}}{\rho_{in}}

   h_{ex2} = h_{su2} + w_{in}

where :math:`\rho_{in}`, :math:`s_{in}`, :math:`P_{in}` and :math:`h_{in}`
describe the gas at the end of the isentropic compression, and
:math:`w_{in}` is the specific internal work. The second term of
:math:`w_{in}` is positive when the built-in volume ratio is too small for the
pressure ratio (under-compression) and negative when it is too large
(over-compression); both cases cost work.

Pressure drop at the discharge
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The gas leaves the discharge chamber (state ex1) through an equivalent nozzle
of diameter :math:`d_{ex}`, without exchanging heat or work, so that
:math:`h_{ex1} = h_{ex2}`. The pressure :math:`P_{ex2}` of the discharge
chamber is the one for which the kinetic energy at the throat of this nozzle
accounts for the expansion down to the exhaust pressure :math:`P_{ex}`:

.. math::

   h_{ex2} = h_{thr,ex} + \frac{C_{ex}^2}{2}

   C_{ex} = \frac{\dot m}{\rho_{thr,ex} \, \pi d_{ex}^2 / 4}

where the throat state (thr,ex) results from an isentropic expansion of the
discharge gas to the larger of :math:`P_{ex}` and the critical pressure, and
:math:`C_{ex}` is the velocity at this throat.

Cooling at the exhaust
~~~~~~~~~~~~~~~~~~~~~~

The gas exchanges heat with the wall before it leaves the compressor, in the
same way as at the supply:

.. math::

   \dot Q_{ex} = \varepsilon_{ex} \, \dot m \, c_{p,ex} \, (T_w - T_{ex1}),
   \qquad
   AU_{ex} = AU_{ex,n} \left(\frac{\dot m}{\dot m_n}\right)^{0.8}

   h_{ex} = h_{ex1} + \frac{\dot Q_{ex}}{\dot m}

where :math:`\varepsilon_{ex}` follows from :math:`AU_{ex}` by the same
expression as :math:`\varepsilon_{su}`.

Power and wall balance
~~~~~~~~~~~~~~~~~~~~~~

The power absorbed by the compressor is the internal power plus the mechanical
losses, which consist of a constant term, a term proportional to the internal
power and a friction torque:

.. math::

   \dot W = \dot m_{in} \, w_{in} + \dot W_{loss}

   \dot W_{loss} = \alpha \, \dot m_{in} \, w_{in} + \dot W_{loss,0}
                  + 2\pi \, C_{loss} \, \frac{N_{rot}}{60}

The mechanical losses heat the wall, which gives this heat back to the fluid
at the supply and at the exhaust, and to the ambient:

.. math::

   \dot W_{loss} = \dot Q_{su} + \dot Q_{ex} + \dot Q_{amb},
   \qquad
   \dot Q_{amb} = AU_{amb} \, (T_w - T_{amb})

Solution and performance indicators
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When the rotational speed is imposed (``mode="N_rot"``), the model solves these
equations for the wall temperature, the mass flow rate, the enthalpy
:math:`h_{ex2}` and the pressure :math:`P_{ex2}`. When the mass flow rate is
imposed (``mode="m_dot"``), it solves them for the wall temperature,
:math:`h_{ex2}` and :math:`P_{ex2}`, and the displacement equation gives the
rotational speed. The model then reports the isentropic efficiency and the
volumetric efficiency,

.. math::

   \varepsilon_{is} = \frac{\dot m \, (h_{ex,is} - h_{su})}{\dot W},
   \qquad
   \varepsilon_{v} = \frac{\dot m}{\rho_{su} \, V_s \, N_{rot}/60}

where :math:`h_{ex,is}` is the specific enthalpy at the end of an isentropic
compression from the supply state to :math:`P_{ex}`, and :math:`\rho_{su}` the
density at the supply.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`AU_{su,n}`, :math:`AU_{ex,n}`
     - heat transfer conductances at the supply and the exhaust, at :math:`\dot m_n`
     - W/K
   * - :math:`AU_{amb}`
     - heat transfer conductance between the wall and the ambient
     - W/K
   * - :math:`A_{leak}`
     - area of the equivalent leakage nozzle
     - m²
   * - :math:`C_{loss}`
     - friction torque
     - N m
   * - :math:`c_p`
     - specific heat capacity at constant pressure
     - J/(kg K)
   * - :math:`d_{ex}`
     - diameter of the equivalent discharge nozzle
     - m
   * - :math:`h`, :math:`s`, :math:`\rho`, :math:`P`, :math:`T`
     - specific enthalpy, specific entropy, density, pressure, temperature
     - SI
   * - :math:`\dot m`, :math:`\dot m_n`
     - mass flow rate, nominal mass flow rate
     - kg/s
   * - :math:`\dot m_{in}`, :math:`\dot m_{leak}`
     - flow rate drawn into the chambers, leakage flow rate
     - kg/s
   * - :math:`N_{rot}`
     - rotational speed
     - rpm
   * - :math:`r_{v,in}`
     - built-in volume ratio
     - –
   * - :math:`T_w`
     - temperature of the fictitious wall
     - K
   * - :math:`V_s`
     - swept volume per revolution
     - m³
   * - :math:`\dot W`, :math:`\dot W_{loss}`, :math:`\dot W_{loss,0}`
     - power absorbed, mechanical losses, constant part of the losses
     - W
   * - :math:`\alpha`
     - share of the internal power lost mechanically
     - –
   * - :math:`\varepsilon_{is}`, :math:`\varepsilon_v`
     - isentropic and volumetric efficiencies
     - –


Assumptions and range of validity
---------------------------------

- The compressor operates in steady state.
- The fluid enters as vapour; the model prints a warning otherwise.
- A single wall temperature represents the whole machine.
- The heat transfer conductances vary with the mass flow rate to the power 0.8.

The model is valid in the range of operating conditions covered by the
measurements on which its parameters were fitted. It applies to volumetric
compressors with a fixed built-in volume ratio, such as scroll and screw
compressors.

.. warning::

   In the current version, a discharge diameter ``d_ex`` equal to zero, which
   is its default value, leaves the pressure of the discharge chamber
   undetermined: it stays at its initial guess of 0.9 times the outlet
   pressure, and the isentropic efficiency can then exceed 1. Give ``d_ex`` a
   positive value.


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
     - supply pressure
     - Pa
   * - ``T_su`` or ``h_su``
     - supply temperature, or supply specific enthalpy
     - K or J/kg
   * - ``P_ex``
     - exhaust pressure
     - Pa
   * - ``N_rot``
     - rotational speed, if ``mode="N_rot"``
     - rpm
   * - ``m_dot``
     - mass flow rate, if ``mode="m_dot"``
     - kg/s
   * - ``T_amb``
     - ambient temperature
     - K
   * - **Parameters**
     -
     -
   * - ``AU_su_n``, ``AU_ex_n``
     - :math:`AU_{su,n}`, :math:`AU_{ex,n}` (default 0, no heat transfer)
     - W/K
   * - ``AU_amb``
     - :math:`AU_{amb}` (default 0)
     - W/K
   * - ``m_dot_n``
     - :math:`\dot m_n` (default 1)
     - kg/s
   * - ``A_leak``
     - :math:`A_{leak}` (default 10⁻¹², no leakage)
     - m²
   * - ``d_ex``
     - :math:`d_{ex}`, see the warning above (default 0)
     - m
   * - ``W_dot_loss_0``
     - :math:`\dot W_{loss,0}` (default 0)
     - W
   * - ``alpha``
     - :math:`\alpha` (default 0)
     - –
   * - ``C_loss``
     - :math:`C_{loss}` (default 0)
     - N m
   * - ``rv_in``
     - :math:`r_{v,in}` (default 2.5)
     - –
   * - ``V_s``
     - :math:`V_s` (default 10⁻⁴)
     - m³
   * - ``V``
     - internal volume, used only to estimate the fluid charge (default 0.015)
     - m³
   * - ``mode``
     - ``"N_rot"`` (speed imposed, flow rate computed) or ``"m_dot"``
       (flow rate imposed, speed computed)
     - –
   * - **Outputs**
     -
     -
   * - ``ex``
     - exhaust state
     - SI
   * - ``W.W_dot``
     - power absorbed, :math:`\dot W`
     - W
   * - ``m_dot`` or ``W.N_rot``
     - computed mass flow rate, or computed rotational speed
     - kg/s or rpm
   * - ``epsilon_is``, ``epsilon_v``
     - :math:`\varepsilon_{is}`, :math:`\varepsilon_v`
     - –
   * - ``T_w``, ``Q_amb.Q_dot``
     - wall temperature, and heat lost to the ambient
     - K, W
   * - ``charge``
     - mass of fluid in the compressor, mean density times ``V``
     - kg

Parameters that are not given take their default value, which neglects the
corresponding effect where possible.


Example
-------

The following example imposes a mass flow rate of 0.1 kg/s of R1233zd(E),
compressed from 3.19 bar and 331 K to 6.06 bar, with the parameters of the
example script of the library:

.. code-block:: python

   from labothappy.component.compressor.compressor_semi_empirical import CompressorSE

   cp = CompressorSE()
   cp.set_parameters(AU_amb=9.97, AU_su_n=10.2, AU_ex_n=2.24, d_ex=0.0182, m_dot_n=0.1,
                     A_leak=3.66e-7, W_dot_loss_0=0.905, alpha=3.22e-3, C_loss=0.0,
                     rv_in=1.7, V_s=1.21e-4, mode="m_dot")
   cp.set_inputs(fluid="R1233zd(E)", P_su=3.19e5, T_su=331.0, P_ex=6.06e5,
                 m_dot=0.1, T_amb=293)
   cp.solve()

   cp.W.N_rot        # 2989 rpm
   cp.W.W_dot        # 1260 W
   cp.ex.T           # 349.8 K
   cp.epsilon_is     # 0.976

The file
``labothappy/component/examples/compressor/compressor_semi_empirical_example.py``
gives the complete script.


Validation
----------

:footcite:t:`lemort2008thesis` developed this model and fitted its parameters
on measurements of scroll machines operated as compressors and as expanders.
The parameters of a given compressor must be fitted again on measurements of
that compressor.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.compressor.compressor_semi_empirical.CompressorSE
