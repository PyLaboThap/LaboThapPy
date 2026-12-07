Splitter
========

``TankSpliter`` divides one stream into several streams, in shares of the mass
flow rate fixed by the user, as at a pipe branch or at the outlet of a
distribution tank. The class name keeps the spelling of the source code.
Because the splitter exchanges no heat or work and causes no pressure drop,
every outlet leaves in the state of the inlet.


Equations
---------

Each outlet receives its share of the inlet flow rate, at the inlet pressure
and enthalpy:

.. math::

   \dot m_{ex,j} = \varphi_j \, \dot m_{su}

   P_{ex,j} = P_{su}

   h_{ex,j} = h_{su}

where :math:`\dot m_{su}`, :math:`P_{su}` and :math:`h_{su}` are the mass flow
rate, the pressure and the specific enthalpy at the inlet,
:math:`\varphi_j` the share of outlet :math:`j`, and :math:`\dot m_{ex,j}`,
:math:`P_{ex,j}` and :math:`h_{ex,j}` the mass flow rate, the pressure and the
specific enthalpy of outlet :math:`j`.


Assumptions and range of validity
---------------------------------

- The splitter operates in steady state and stores no fluid.
- It exchanges no heat and no work, and causes no pressure drop.
- Every outlet leaves in the state of the inlet, including a two-phase state,
  whose vapour quality is the same at every outlet.

The shares must sum to 1 within 10⁻³, otherwise the model raises an error.
Because the model does not rescale the shares, the outlet flow rates sum to
the inlet flow rate times the sum of the shares. With shares of 0.3, 0.4 and
0.2995, 0.05 % of the inlet flow rate is lost.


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
   * - ``T_su``, ``h_su`` or ``x_su``
     - inlet temperature, specific enthalpy or vapour quality
     - K, J/kg or –
   * - ``m_dot``
     - inlet mass flow rate
     - kg/s
   * - **Parameters**
     -
     -
   * - ``outlet_repartition``
     - shares :math:`\varphi_j` of the outlets, given to the constructor,
       ``TankSpliter(outlet_repartition=[0.3, 0.4, 0.3])``; a ``geom`` object
       whose attribute ``flow_coef`` holds the shares can replace it
     - –
   * - **Outputs**
     -
     -
   * - ``ex_1`` ... ``ex_n``
     - outlet states and mass flow rates, one connector per share
     - SI

The model raises an error, instead of printing a message, when an input is
missing.


Example
-------

The following example divides 13.8 kg/s of cyclopentane at 0.8 bar and
283.15 K into three streams:

.. code-block:: python

   from labothappy.component.tank.tank_spliter import TankSpliter

   splitter = TankSpliter(outlet_repartition=[0.3, 0.4, 0.3])
   splitter.set_inputs(fluid="Cyclopentane", P_su=0.8e5, T_su=283.15, m_dot=13.8)
   splitter.solve()

   splitter.ex_1.m_dot   # 4.14 kg/s
   splitter.ex_2.m_dot   # 5.52 kg/s
   splitter.ex_3.m_dot   # 4.14 kg/s

The file ``labothappy/component/examples/tank/tank_spliter_example.py`` gives
the complete script.


API
---

.. autoclass:: labothappy.component.tank.tank_spliter.TankSpliter
