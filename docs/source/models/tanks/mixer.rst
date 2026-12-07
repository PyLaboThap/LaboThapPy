Mixer
=====

``TankMixer`` mixes several streams of the same fluid into a single stream, as
in a mixing tank or at a pipe junction. Because it assumes that the mixing is
perfect and exchanges no heat, the outlet mass flow rate is the sum of the
inlet flow rates and the outlet specific enthalpy is the mass-weighted mean of
the inlet enthalpies.


Equations
---------

The mass and energy balances of the mixer give the outlet flow rate and
enthalpy:

.. math::

   \dot m_{ex} = \sum_{i=1}^{n} \dot m_{su,i}

   h_{ex} = \frac{1}{\dot m_{ex}} \sum_{i=1}^{n} \dot m_{su,i} \, h_{su,i}

where :math:`n` is the number of inlets, :math:`\dot m_{su,i}` and
:math:`h_{su,i}` the mass flow rate and the specific enthalpy of inlet
:math:`i`, and :math:`\dot m_{ex}` and :math:`h_{ex}` those of the outlet. If
the total flow rate is zero, the outlet takes the enthalpy of inlet 1.

The outlet pressure is the mean of the inlet pressures when every inlet
pressure lies within 100 Pa of that mean, and the lowest inlet pressure
otherwise:

.. math::

   P_{ex} = \bar P = \frac{1}{n} \sum_{i=1}^{n} P_{su,i}
   \quad \text{if } |P_{su,i} - \bar P| \le 100 \text{ Pa for every } i

   P_{ex} = \min_i P_{su,i} \quad \text{otherwise}

where :math:`P_{su,i}` is the pressure of inlet :math:`i` and :math:`P_{ex}`
the outlet pressure. CoolProp computes the outlet state from :math:`P_{ex}` and
:math:`h_{ex}`.


Assumptions and range of validity
---------------------------------

- The mixer operates in steady state and stores no fluid.
- The mixing is perfect, so a single state leaves the mixer.
- The mixer exchanges no heat and no work, and changes in kinetic energy are
  negligible.
- All inlets carry the same fluid; otherwise the model raises an error.

The model conserves mass and energy exactly. Because it balances enthalpies,
it also applies when the outlet is two-phase. For instance, equal flow rates
of liquid R1233zd(E) at 300 K and of its vapour at 340 K, both at 2 bar, leave
as a mixture of vapour quality 0.53. The model computes no pressure loss. When the
inlet pressures differ by more than 100 Pa from their mean, it gives the outlet
the lowest inlet pressure without a message.

.. warning::

   In the current version, ``set_inputs`` accepts the inputs of inlets 1 and 2
   only. For a mixer with three inlets or more, it raises
   ``ValueError: Unrecognized input keys`` for the inputs of inlet 3 and
   beyond. These inlets must be set on their connectors, for instance
   ``mixer.su_3.set_properties(fluid="Water", P=2e5, T=300.0)`` and
   ``mixer.su_3.set_m_dot(1.0)``. The model then prints that it is not
   calculable, because it looks for these inputs among the inputs of the
   component, but it solves the mixer with the states of the connectors, and
   the result conserves mass and energy.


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
   * - ``fluid_su_i``
     - fluid of inlet :math:`i`, by its CoolProp name
     - –
   * - ``P_su_i``
     - pressure of inlet :math:`i`
     - Pa
   * - ``T_su_i`` or ``h_su_i``
     - temperature or specific enthalpy of inlet :math:`i`
     - K or J/kg
   * - ``m_dot_su_i``
     - mass flow rate of inlet :math:`i`
     - kg/s
   * - **Parameters**
     -
     -
   * - ``n_inlets``
     - number of inlets, given to the constructor, ``TankMixer(n_inlets=2)``
     - –
   * - **Outputs**
     -
     -
   * - ``ex``
     - outlet state and mass flow rate (``ex.T``, ``ex.h``, ``ex.m_dot`` ...)
     - SI

The inlet connectors are ``su_1`` to ``su_n``.


Example
-------

The following example mixes 1 kg/s of water at 323.15 K with 1 kg/s of water
at 373.15 K, both at 2 bar:

.. code-block:: python

   from labothappy.component.tank.tank_mixer import TankMixer

   mixer = TankMixer(n_inlets=2)
   mixer.set_inputs(
       fluid_su_1="Water", P_su_1=2e5, T_su_1=323.15, m_dot_su_1=1.0,
       fluid_su_2="Water", P_su_2=2e5, T_su_2=373.15, m_dot_su_2=1.0)
   mixer.solve()

   mixer.ex.m_dot   # 2.0 kg/s
   mixer.ex.T       # 348.20 K

The outlet temperature exceeds the mean of the inlet temperatures, 348.15 K,
because the specific heat capacity of water rises between the two inlet
temperatures. The file
``labothappy/component/examples/tank/tank_mixer_example.py`` gives the
complete script.


API
---

.. autoclass:: labothappy.component.tank.tank_mixer.TankMixer
