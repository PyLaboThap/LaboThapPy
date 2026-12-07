Characteristic curves scaled by similarity
==========================================

``PumpCurveSimilarity`` represents a centrifugal pump by its characteristic
curves, which a manufacturer gives at one rotational speed, called the rated
speed. These curves give three quantities as functions of the volume flow rate.
The first is the head, which is the pressure rise expressed as a height of the
liquid pumped. The second is the isentropic efficiency. The third is the net
positive suction head required (NPSH required). The net positive suction head
is the difference between the pressure at the pump inlet and the vapour
pressure of the liquid, expressed as a height of liquid, and the pump requires
a minimum value of it to avoid cavitation, which is the formation of vapour
bubbles in the impeller. The similarity laws, also called affinity laws, scale
these curves to any other speed :footcite:p:`gulich2014pumps`. The model can
therefore compute the flow rate that the pump delivers against a given pressure
rise at a given speed, or the speed at which it delivers a given flow rate
against a given pressure rise.


Equations
---------

The model works with volume flow rates in m³/h and heads in m, the units of
manufacturers' datasheets.

Head
~~~~

The model converts the pressure rise into a head with the density at the
inlet:

.. math::

   \Delta H = \frac{P_{ex} - P_{su}}{\rho_{su} \, g}

where :math:`\Delta H` is the head, :math:`P_{su}` and :math:`P_{ex}` the inlet
and outlet pressures, :math:`\rho_{su}` the density at the inlet and
:math:`g = 9.81` m/s² the acceleration of gravity. Because one density applies
to the whole pump, this relation treats the liquid as incompressible.

Similarity laws
~~~~~~~~~~~~~~~

When the pump turns at a speed :math:`N`, the flow rate of each point of the
curves scales with the speed, and the head and the NPSH required scale with its
square. The curves at speed :math:`N` follow from the curves at the rated
speed:

.. math::

   \Delta H_N(\dot V) = \left(\frac{N}{N_{rated}}\right)^2
   \Delta H_{rated}\left(\dot V \, \frac{N_{rated}}{N}\right)

   \eta_N(\dot V) = \eta_{rated}\left(\dot V \, \frac{N_{rated}}{N}\right)

   NPSH_{r,N}(\dot V) = \left(\frac{N}{N_{rated}}\right)^2
   NPSH_{r,rated}\left(\dot V \, \frac{N_{rated}}{N}\right)

where :math:`\dot V` is the volume flow rate, :math:`N_{rated}` the rated
speed, :math:`\Delta H_{rated}`, :math:`\eta_{rated}` and
:math:`NPSH_{r,rated}` the curves of head, isentropic efficiency and NPSH
required at the rated speed, and :math:`\Delta H_N`, :math:`\eta_N` and
:math:`NPSH_{r,N}` the same curves at speed :math:`N`. The argument
:math:`\dot V N_{rated}/N` is the equivalent flow rate, which is the flow rate
at the rated speed that corresponds to :math:`\dot V` at speed :math:`N`. The
efficiency at the equivalent flow rate does not change with the speed. Between
the points given by the manufacturer, the model interpolates the curves
linearly; beyond the first and the last point, it extrapolates them linearly.

Operating point
~~~~~~~~~~~~~~~

Three modes set which two of the pressure rise, the flow rate and the speed are
imposed.

When the outlet pressure and the speed are imposed (``mode="P_N"``), the model
reads the volume flow rate on the head curve at speed :math:`N`, and deduces the
mass flow rate:

.. math::

   \Delta H_N(\dot V) = \Delta H

   \dot m = \frac{\rho_{su} \, \dot V}{3600}

where :math:`\dot m` is the mass flow rate and the factor 3600 converts m³/h
to m³/s.

When the outlet pressure and the mass flow rate are imposed (``mode="P_M"``),
the model computes :math:`\dot V = 3600 \, \dot m / \rho_{su}` and finds, by
bisection between 1 rpm and :math:`5 N_{rated}`, the speed :math:`N` at which
:math:`\Delta H_N(\dot V) = \Delta H`.

When the mass flow rate and the speed are imposed (``mode="M_N"``), the model
reads the head on the curve, :math:`\Delta H = \Delta H_N(\dot V)`, and
computes the outlet pressure :math:`P_{ex} = P_{su} + \rho_{su} \, g \, \Delta H`.
The warning below concerns this mode.

In the modes ``"P_N"`` and ``"P_M"``, the isentropic efficiency and the NPSH
required follow from the curves at the operating point,
:math:`\eta = \eta_N(\dot V)` and :math:`NPSH_r = NPSH_{r,N}(\dot V)`.

Outlet state and power
~~~~~~~~~~~~~~~~~~~~~~

The outlet state and the power follow from the isentropic efficiency, as in the
:doc:`constant-efficiency model <constant_efficiency>`:

.. math::

   h_{ex,is} = h(P_{ex}, s_{su})

   h_{ex} = h_{su} + \frac{h_{ex,is} - h_{su}}{\eta}

   \dot W = \dot m \, (h_{ex} - h_{su})

   \dot W_{hyd} = g \, \Delta H \, \dot m

where :math:`h_{su}` and :math:`s_{su}` are the specific enthalpy and the
specific entropy at the inlet, :math:`h_{ex,is}` the specific enthalpy at the
end of an isentropic compression to :math:`P_{ex}`, :math:`h_{ex}` the actual
specific enthalpy at the outlet, :math:`\dot W` the power absorbed by the pump
and :math:`\dot W_{hyd}` the hydraulic power, which the model reports for
comparison. CoolProp computes the fluid properties.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`g`
     - acceleration of gravity, 9.81
     - m/s²
   * - :math:`h`, :math:`s`, :math:`\rho`, :math:`P`
     - specific enthalpy, specific entropy, density, pressure
     - SI
   * - :math:`\dot m`
     - mass flow rate
     - kg/s
   * - :math:`N`, :math:`N_{rated}`
     - rotational speed, rated speed
     - rpm
   * - :math:`NPSH_r`
     - net positive suction head required
     - m
   * - :math:`\Delta H`
     - head
     - m
   * - :math:`\dot V`
     - volume flow rate
     - m³/h
   * - :math:`\dot W`, :math:`\dot W_{hyd}`
     - power absorbed, hydraulic power
     - W
   * - :math:`\eta`
     - isentropic efficiency
     - –


Assumptions and range of validity
---------------------------------

- The pump operates in steady state.
- The head follows from the density at the inlet, as for an incompressible
  liquid.
- The similarity laws hold, so the pump behaves at any speed as a
  geometrically similar pump.
- The pump exchanges no heat with the ambient.
- If the inlet state is two-phase, with a vapour quality above 0 and up to 1,
  the model replaces it with saturated liquid at the inlet pressure before it
  computes the pump.

The model is valid within the range of flow rates covered by the curves,
scaled to the speed. Beyond this range it extrapolates the curves linearly. In
mode ``"P_N"`` it then prints "Flowrate outside possible range. Impossible
operation." but still marks the pump as solved; in mode ``"P_M"`` it prints no
message. Reading the flow rate on the head curve in mode ``"P_N"`` requires a
head that decreases with the flow rate along the whole curve. The model
computes the NPSH required but not the NPSH available at the inlet, so it does
not detect cavitation.

.. warning::

   In mode ``"P_N"``, a head above the one the scaled curve reaches at its
   lowest flow rate gives a negative flow rate. With the curves of the example
   below at 2400 rpm, water at 1 bar pumped to 6 bar requires a head of 51 m,
   whereas the scaled curve reaches 39 m. The model returns
   :math:`\dot V` = −56 m³/h, :math:`\eta` = −0.78 and :math:`\dot W` = 10.0 kW,
   and marks the pump as solved.

.. warning::

   In the current version, mode ``"M_N"`` stops with ``KeyError: 'P_ex'``,
   because the method that updates the outlet connector reads the outlet
   pressure from the inputs, where this mode does not give it. In addition,
   this mode reads the efficiency and the NPSH required on the curves at the
   rated speed at the actual flow rate, without the similarity laws. At
   2000 rpm and 40 m³/h of water, it gives :math:`\eta` = 0.69 and
   :math:`NPSH_r` = 1.40 m, whereas the modes ``"P_N"`` and ``"P_M"`` give
   0.78 and 0.93 m at the same operating point.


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
     - outlet pressure, in modes ``"P_N"`` and ``"P_M"``
     - Pa
   * - ``N_rot``
     - rotational speed, in modes ``"P_N"`` and ``"M_N"``
     - rpm
   * - ``m_dot``
     - mass flow rate, in modes ``"P_M"`` and ``"M_N"``
     - kg/s
   * - **Parameters**
     -
     -
   * - ``V_dot_curve``
     - volume flow rates of the points of the curves at the rated speed, in
       increasing order, as a NumPy array (a list fails)
     - m³/h
   * - ``Delta_H_curve``
     - head at these points, NumPy array
     - m
   * - ``eta_is_curve``
     - isentropic efficiency at these points, NumPy array
     - –
   * - ``NPSH_r_curve``
     - NPSH required at these points, NumPy array
     - m
   * - ``N_rot_rated``
     - rated speed, :math:`N_{rated}`
     - rpm
   * - ``mode``
     - ``"P_N"`` (outlet pressure and speed imposed), ``"P_M"`` (outlet
       pressure and mass flow rate imposed) or ``"M_N"`` (mass flow rate and
       speed imposed)
     - –
   * - **Outputs**
     -
     -
   * - ``ex``
     - outlet state
     - SI
   * - ``W.W_dot``, ``W.w``
     - power absorbed, :math:`\dot W`, and specific work
     - W, J/kg
   * - ``su.m_dot``
     - computed mass flow rate, in mode ``"P_N"``
     - kg/s
   * - ``W.N_rot``
     - computed rotational speed, in mode ``"P_M"``
     - rpm
   * - ``V_dot``
     - volume flow rate, :math:`\dot V`
     - m³/h
   * - ``eta_is``
     - isentropic efficiency at the operating point, :math:`\eta`
     - –
   * - ``NPSH_r``
     - NPSH required at the operating point
     - m
   * - ``W_dot_hyd``
     - hydraulic power, :math:`\dot W_{hyd}`
     - W


Example
-------

The following example uses the curves of a pump given at 2900 rpm for water at
20 °C. It runs the pump at 2400 rpm and computes the flow rate of water that it
delivers from 1 bar to 4 bar:

.. code-block:: python

   import numpy as np
   from labothappy.component.pump.pump_curve_similarity import PumpCurveSimilarity

   pump = PumpCurveSimilarity()
   pump.set_parameters(
       V_dot_curve=np.array([20, 30, 40, 50, 60, 70, 80]),          # m3/h
       Delta_H_curve=np.array([57, 55, 52, 49, 45, 42, 36]),        # m
       eta_is_curve=np.array([0.45, 0.59, 0.69, 0.75, 0.79, 0.79, 0.75]),
       NPSH_r_curve=np.array([1.1, 1.1, 1.4, 1.8, 2.0, 3.0, 4.7]),  # m
       N_rot_rated=2900, mode="P_N")
   pump.set_inputs(fluid="Water", P_su=1e5, T_su=293.15, P_ex=4e5, N_rot=2400)
   pump.solve()

   pump.V_dot       # 50.4 m3/h
   pump.su.m_dot    # 13.97 kg/s
   pump.eta_is      # 0.79
   pump.NPSH_r      # 1.43 m
   pump.W.W_dot     # 5319 W
   pump.W_dot_hyd   # 4200 W

Imposing the mass flow rate found here in mode ``"P_M"`` gives back the speed
of 2400 rpm. The file
``labothappy/component/examples/pump/pump_curve_similarity_example.py`` runs a
CO\ :sub:`2` pump in mode ``"P_N"`` and draws its curves at four speeds with
the method ``plot_characteristic_curves``. The argument ``rho_curve`` of this
method is the density of the liquid for which the curves were given, and it
serves only to draw the shaft power.

The note :download:`PumpCurveSimilarity.pdf <../../_static/pdf_files/PumpCurveSimilarity.pdf>`
presents the model and the datasheet from which the curves of the example are
taken. The note :download:`PumpSimLaw.pdf <../../_static/pdf_files/PumpSimLaw.pdf>`
describes an earlier version of the model, which fitted polynomials to the head
and power curves and corrected the power for the density of the fluid; the
current code does neither.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.pump.pump_curve_similarity.PumpCurveSimilarity
