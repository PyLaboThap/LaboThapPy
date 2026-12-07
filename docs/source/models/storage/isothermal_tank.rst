Isothermal tank
===============

``TankIsothermal`` represents a tank of liquid whose content is perfectly
mixed, so that it has a single temperature at any time. The tank fills
(mode ``"Charge"``) or empties (mode ``"Discharge"``) over successive time
steps, and the model follows its filling rate, which is the share of its
volume occupied by liquid, and a state of charge.

.. warning::

   In the current version, the module ``tank_isothermal.py`` cannot be
   imported. It ends with test code that runs at import, in the mode
   ``"Discharge"``, and this mode stops with a ``TypeError``: the flow rate
   given as ``m_dot`` is stored on the inlet connector, whereas the mode reads
   it on the outlet connector, first as ``ex.m_dot`` and then as
   ``ex.mdot``, which does not exist. The mode ``"Discharge"`` also multiplies
   the flow rate by the density instead of dividing it, and takes the filling
   rate as the smaller of 0 and the computed value, which is never positive.
   In the mode ``"Charge"``, the connector of the tank receives the specific
   enthalpy of the mixed content but keeps its initial temperature, and the
   next step starts again from this temperature, so the tank never warms up.
   The equations below describe the mode ``"Charge"`` as written in the code.


Equations
---------

In the mode ``"Charge"``, liquid enters during a time step and mixes with the
content of the tank:

.. math::

   V_0 = \phi \, V, \qquad
   V_1 = \min\left( V_0 + \frac{\dot m}{\rho_{su}} \, \Delta t, \; V \right), \qquad
   \phi \leftarrow \frac{V_1}{V}

   h_1 = \frac{V_0 \, \rho_0 \, h_0 + \dot m \, \Delta t \, h_{su}}
              {V_0 \, \rho_0 + \dot m \, \Delta t}

   SOC = \frac{\phi \, \rho_{sto} \, h_1}{\rho_{max} \, h_{max}}

where :math:`V` is the volume of the tank, :math:`\phi` its filling rate,
:math:`V_0` and :math:`V_1` the volumes of liquid at the beginning and at the
end of the step, :math:`\dot m` the mass flow rate entering the tank,
:math:`\rho_{su}` and :math:`h_{su}` the density and the specific enthalpy of
the entering liquid, :math:`\Delta t` the time step, :math:`\rho_0` and
:math:`h_0` the density and the specific enthalpy of the content at the
beginning of the step, computed from the temperature and the pressure of the
tank, :math:`h_1` the specific enthalpy after mixing, :math:`\rho_{sto}` the
density read on the connector of the tank, :math:`SOC` the state of charge,
and :math:`\rho_{max}` and :math:`h_{max}` the density and the specific
enthalpy of the liquid at the higher of the inlet and tank temperatures. The heat
connector ``Q_dot`` receives :math:`\dot m \, h_{su}`, which is the enthalpy
flow rate of the entering liquid rather than a heat flow rate. When the tank
is full, the volume stops at :math:`V` but the mass balance still counts all
the liquid that entered.

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`h_0`, :math:`h_1`, :math:`h_{su}`, :math:`h_{max}`
     - specific enthalpy of the content before and after mixing, of the
       entering liquid, at the higher temperature
     - J/kg
   * - :math:`\dot m`
     - mass flow rate entering the tank
     - kg/s
   * - :math:`SOC`
     - state of charge
     - –
   * - :math:`V`, :math:`V_0`, :math:`V_1`
     - volume of the tank, of liquid before and after the step
     - m³
   * - :math:`\Delta t`
     - time step
     - s
   * - :math:`\phi`
     - filling rate
     - –
   * - :math:`\rho_0`, :math:`\rho_{su}`, :math:`\rho_{sto}`, :math:`\rho_{max}`
     - density of the content before the step, of the entering liquid, on the
       connector of the tank, at the higher temperature
     - kg/m³


Assumptions and range of validity
---------------------------------

- The content of the tank is perfectly mixed.
- The tank exchanges no heat with the ambient: the parameter ``HeatLoss`` is
  required but not used.
- The pressure of the tank is the one given by ``set_initial_conditions`` and
  does not change.

The model applies to a liquid, without vaporisation in the tank.


Inputs, parameters and outputs
------------------------------

The fluid is given when the tank is created, ``TankIsothermal(fluid)``.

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
     - fluid, by its CoolProp name
     - –
   * - ``T_su``, ``P_su``
     - temperature and pressure of the entering liquid (mode ``"Charge"``)
     - K, Pa
   * - ``T_ex``, ``P_ex``
     - temperature and pressure of the leaving liquid (mode ``"Discharge"``)
     - K, Pa
   * - ``m_dot``
     - mass flow rate, :math:`\dot m`
     - kg/s
   * - **Parameters**
     -
     -
   * - ``Vol``
     - volume of the tank, :math:`V`
     - m³
   * - ``DT``
     - time step, :math:`\Delta t`
     - s
   * - ``HeatLoss``
     - heat loss, required but not used
     - –
   * - **Initial state and mode**
     -
     -
   * - ``set_initial_conditions(T_init, P_init, FR_init)``
     - temperature, pressure and filling rate of the tank at the start
     - K, Pa, –
   * - ``set_mode(mode)``
     - ``"Charge"`` (default) or ``"Discharge"``
     - –
   * - **Outputs**
     -
     -
   * - ``FR``, ``SOC``
     - filling rate :math:`\phi` and state of charge :math:`SOC`
     - –
   * - ``sto_fluid``
     - state of the content of the tank
     - SI
   * - ``Q_dot.Q_dot``
     - enthalpy flow rate of the entering liquid, :math:`\dot m \, h_{su}`
     - W


Example
-------

No example runs in the current version, because the module cannot be
imported. The class is meant to be used as follows:

.. code-block:: python

   from labothappy.component.storage.tank_isothermal import TankIsothermal

   tank = TankIsothermal("Water")
   tank.set_inputs(fluid="Water", T_su=95 + 273.15, P_su=10e5, m_dot=1)
   tank.set_parameters(Vol=3, DT=60, HeatLoss=0)
   tank.set_mode("Charge")
   tank.set_initial_conditions(60 + 273.15, 10e5, 0.5)
   tank.solve()

When the class is run without the test code that ends the module, this step
raises the filling rate of the half-full tank of 3 m³ from 0.5 to 0.521, and
gives a mixed content of 257.7 kJ/kg, which corresponds to 61.3 °C at 10 bar;
the temperature of the tank, ``tank.sto_fluid.T``, stays at 60.0 °C.


API
---

The reference of the class ``labothappy.component.storage.tank_isothermal.TankIsothermal``
cannot be generated from its source in the current version, because the
documentation tool must import the module, which fails as explained in the
warning above.
