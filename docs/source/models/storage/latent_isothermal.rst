Isothermal latent storage, constant pinch
=========================================

``StorageLatentIsothermalCstePinch`` represents a latent heat store as a
working fluid sees it when it exchanges heat with the store. The store holds a
phase-change material, which stores heat as it melts and releases it as it
solidifies, and it stays at its melting temperature. It is therefore an
isothermal heat source for a fluid that evaporates in it, and an isothermal
heat sink for a fluid that condenses in it. The model imposes the pinch, which
is the smallest temperature difference between the fluid and the store, and
the superheating or subcooling of the fluid at the outlet; it deduces the
saturation pressure of the fluid and the heat flow rate. The store has no
capacity limit, so the model describes one operating point, whatever the heat
already stored.


Equations
---------

The temperature of the store, :math:`T_{sto}`, is the parameter ``T_sto``. When
this parameter is not given, it is the triple-point temperature of the fluid
``sto_fluid`` in CoolProp, for instance 273.16 K for water, which then
represents an ice store. The model compares the inlet temperature of the
working fluid, :math:`T_{su}`, with :math:`T_{sto}` to decide whether the fluid
evaporates or condenses. Because the temperature of the fluid varies
monotonically along the exchange whereas that of the store is constant, the
pinch occurs at the outlet of the fluid.

Evaporation
~~~~~~~~~~~

When :math:`T_{su} \leq T_{sto}`, the fluid takes heat from the store. The
outlet and saturation temperatures follow from the pinch and the
superheating:

.. math::

   T_{ex} = T_{sto} - \Delta T_{pp}, \qquad
   T_{sat} = T_{ex} - \Delta T_{sh}, \qquad
   P_{sat} = P_{sat}(T_{sat})

   \dot Q = \dot m \, (h_{ex} - h_{su}) = \dot Q_1 + \dot Q_2 + \dot Q_3

   \dot Q_1 = \dot m \, (h_l - h_{su}), \qquad
   \dot Q_2 = \dot m \, (h_v - h_l), \qquad
   \dot Q_3 = \dot m \, (h_{ex} - h_v)

where :math:`T_{ex}` is the outlet temperature of the fluid,
:math:`\Delta T_{pp}` the pinch, :math:`\Delta T_{sh}` the superheating at the
outlet, :math:`T_{sat}` and :math:`P_{sat}` the saturation temperature and
pressure of the fluid, :math:`\dot Q` the heat flow rate drawn from the store,
:math:`\dot m` the mass flow rate, :math:`h_l` and :math:`h_v` the specific
enthalpies of the saturated liquid and vapour at :math:`T_{sat}`,
:math:`h_{ex} = h(P_{sat}, T_{ex})` the outlet enthalpy and
:math:`h_{su} = h(P_{sat}, T_{su})` the inlet enthalpy. The three terms are
the heat that brings the liquid to saturation, the heat of evaporation and the
heat of superheating. The model solves only if
:math:`T_{su} \leq T_{sat} + 0.01` K.

Condensation
~~~~~~~~~~~~

When :math:`T_{su} > T_{sto}`, the fluid gives heat to the store, and the
equations are symmetrical:

.. math::

   T_{ex} = T_{sto} + \Delta T_{pp}, \qquad
   T_{sat} = T_{ex} + \Delta T_{sc}, \qquad
   P_{sat} = P_{sat}(T_{sat})

   \dot Q = \dot m \, (h_{su} - h_{ex}) = \dot Q_1 + \dot Q_2 + \dot Q_3

   \dot Q_1 = \dot m \, (h_{su} - h_v), \qquad
   \dot Q_2 = \dot m \, (h_v - h_l), \qquad
   \dot Q_3 = \dot m \, (h_l - h_{ex})

where :math:`\Delta T_{sc}` is the subcooling at the outlet and :math:`\dot Q`
the heat flow rate given to the store. The three terms are the heat of
desuperheating, of condensation and of subcooling. The model solves only if
:math:`T_{su} \geq T_{sat}`.

In both cases, the pressure of the fluid is the saturation pressure. The model
sets the inlet pressure to :math:`P_{sat}` and the outlet pressure to
:math:`P_{sat} - \Delta P`, where :math:`\Delta P` is the optional parameter
``DP``.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`h_{su}`, :math:`h_{ex}`
     - specific enthalpy of the fluid at the inlet and at the outlet
     - J/kg
   * - :math:`h_l`, :math:`h_v`
     - specific enthalpy of the saturated liquid and vapour at :math:`T_{sat}`
     - J/kg
   * - :math:`\dot m`
     - mass flow rate of the fluid
     - kg/s
   * - :math:`P_{sat}`, :math:`T_{sat}`
     - saturation pressure and temperature of the fluid
     - Pa, K
   * - :math:`\dot Q`
     - heat flow rate exchanged with the store
     - W
   * - :math:`\dot Q_1`, :math:`\dot Q_2`, :math:`\dot Q_3`
     - single-phase heat at the inlet side, latent heat, single-phase heat at
       the outlet side
     - W
   * - :math:`T_{sto}`
     - temperature of the store
     - K
   * - :math:`T_{su}`, :math:`T_{ex}`
     - temperature of the fluid at the inlet and at the outlet
     - K
   * - :math:`\Delta P`
     - pressure drop of the fluid
     - Pa
   * - :math:`\Delta T_{pp}`
     - pinch
     - K
   * - :math:`\Delta T_{sh}`, :math:`\Delta T_{sc}`
     - superheating and subcooling at the outlet
     - K


Assumptions and range of validity
---------------------------------

- The store is at a uniform and constant temperature, and its capacity is
  unlimited.
- The exchange is steady, without heat loss to the ambient.
- The fluid enters at the saturation pressure, as a subcooled liquid when it
  evaporates and as a superheated vapour when it condenses.
- The pressure drop, if any, applies between the inlet and the outlet; the
  saturation temperature is that of the inlet pressure.

When the fluid enters as a two-phase mixture, at its saturation temperature,
CoolProp cannot compute :math:`h(P_{sat}, T_{su})` and the model uses the
input ``h_su`` instead. The total :math:`\dot Q` remains correct, but
:math:`\dot Q_1` becomes negative and :math:`\dot Q_2` counts the whole latent
heat: for propane that enters the evaporator as a mixture at 263.16 K, after
expansion of a saturated liquid at 303.15 K, at 0.05 kg/s from an ice store
with a pinch and a superheating of 5 K, :math:`\dot Q` = 14.66 kW, with
:math:`\dot Q_1` = −5.17 kW and :math:`\dot Q_2` = 19.41 kW. When the inlet
temperature does not allow the pinch and the superheating or subcooling,
``solve`` returns without a message and ``solved`` stays false.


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
   * - ``sto_fluid``
     - CoolProp name of the material of the store, used for
       :math:`T_{sto}` when ``T_sto`` is not given (see the note below)
     - –
   * - ``T_su``
     - inlet temperature, :math:`T_{su}`
     - K
   * - ``h_su``
     - inlet specific enthalpy, used only when :math:`(P_{sat}, T_{su})` does
       not define the inlet state
     - J/kg
   * - ``m_dot``
     - mass flow rate, :math:`\dot m`
     - kg/s
   * - **Parameters**
     -
     -
   * - ``Pinch``
     - pinch, :math:`\Delta T_{pp}`
     - K
   * - ``Delta_T_sh_sc``
     - superheating :math:`\Delta T_{sh}` (evaporation) or subcooling
       :math:`\Delta T_{sc}` (condensation) at the outlet
     - K
   * - ``T_sto``
     - temperature of the store, :math:`T_{sto}` (optional)
     - K
   * - ``DP``
     - pressure drop of the fluid, :math:`\Delta P` (optional, default 0)
     - Pa
   * - **Outputs**
     -
     -
   * - ``ex``
     - outlet state (``ex.T``, ``ex.p``)
     - SI
   * - ``Q_dot.Q_dot``
     - heat flow rate, :math:`\dot Q`, positive in both modes
     - W
   * - ``P_sat``, ``T_sat``
     - saturation pressure and temperature of the fluid
     - Pa, K
   * - ``Q_dot_1``, ``Q_dot_2``, ``Q_dot_3``
     - :math:`\dot Q_1`, :math:`\dot Q_2`, :math:`\dot Q_3`
     - W
   * - ``sto_fluid``
     - state of the store (``sto_fluid.T`` = :math:`T_{sto}`, pressure
       101 325 Pa)
     - SI

.. note::

   ``sto_fluid`` is a required input, but ``set_inputs`` does not recognise it
   and raises a ``ValueError``; once it is stored, every later call to
   ``set_inputs`` raises the same error. Set the other inputs first, and then
   ``sto_fluid`` directly in the dictionary ``inputs``, as in the example
   below.


Example
-------

The following example condenses 0.1 kg/s of R1233zd(E), which enters at
413.15 K, against a store at 391.85 K, the melting temperature of erythritol,
with a pinch and a subcooling of 5 K:

.. code-block:: python

   from labothappy.component.storage.storage_latent_isoT_cste_pinch import (
       StorageLatentIsothermalCstePinch)

   st = StorageLatentIsothermalCstePinch()
   st.set_inputs(fluid="R1233zd(E)", T_su=413.15, h_su=4.978e5, m_dot=0.1)
   st.inputs["sto_fluid"] = "Water"   # required, see the note above
   st.set_parameters(Pinch=5, Delta_T_sh_sc=5, T_sto=391.85)
   st.solve()

   st.ex.T          # 396.85 K
   st.T_sat         # 401.85 K
   st.P_sat         # 1.862e6 Pa
   st.Q_dot.Q_dot   # 13 609 W

Of the 13.6 kW given to the store, 1.50 kW come from desuperheating, 11.32 kW
from condensation and 0.80 kW from subcooling. Because ``T_sto`` is given,
``sto_fluid`` serves here only to satisfy the inputs. The method ``plot_disc``
draws the temperature of the fluid and of the store against the heat flow
rate.


API
---

.. autoclass:: labothappy.component.storage.storage_latent_isoT_cste_pinch.StorageLatentIsothermalCstePinch
