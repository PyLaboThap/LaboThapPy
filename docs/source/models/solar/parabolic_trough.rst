Parabolic trough collector
==========================

``PTCollector`` computes the heat that a parabolic trough collector gives to
the fluid flowing through its receiver tube, and the outlet state of the fluid.
A parabolic trough collector is a long mirror of parabolic cross-section that
concentrates the direct radiation of the sun onto a tube placed along its focal
line. The model divides the tube into segments along the flow and applies to
each segment a collector efficiency that the user supplies as a function of the
irradiance and of the temperature difference between the fluid and the
ambient. The efficiency therefore carries both the optical losses and the heat
losses of the collector.


Equations
---------

The tube of length :math:`L` is divided into :math:`n` segments of length
:math:`L_d = L/n`. In segment :math:`i`, the solar power that reaches the
aperture of the collector and the heat given to the fluid are

.. math::

   \dot Q_{sun,i} = DNI \cos\theta \; W L_d

   \dot Q_i = \eta_{coll}\left( DNI, \; T_i - T_{amb} \right) \dot Q_{sun,i}

   h_{i+1} = h_i + \frac{\dot Q_i}{\dot m}, \qquad P_{i+1} = P_i,
   \qquad T_{i+1} = T(h_{i+1}, P_{i+1})

where :math:`DNI` is the direct normal irradiance, which is the solar power
received per unit area by a surface facing the sun, :math:`\theta` the
incidence angle between the rays of the sun and the normal to the aperture,
:math:`W` the width of the aperture, :math:`\eta_{coll}` the collector
efficiency, :math:`T_i`, :math:`h_i` and :math:`P_i` the temperature, the
specific enthalpy and the pressure of the fluid at the inlet of segment
:math:`i`, :math:`T_{amb}` the ambient temperature and :math:`\dot m` the mass
flow rate. CoolProp gives the temperature from the enthalpy and the pressure.
The heat given to the fluid by the whole collector is

.. math::

   \dot Q = \sum_{i=1}^{n} \dot Q_i

and the outlet state of the fluid is that of the last segment.

The function :math:`\eta_{coll}` is the parameter ``coll_eff``, called as
``coll_eff(DNI, T_i - T_amb)``. The geometry class ``PT_Collector_Geom``, set
with ``set_parameters("Soponova_MicroCSP")``, provides one for the SopoNova
MicroCSP collector, as a bicubic spline through a table of efficiencies from
0.351 to 0.652, for irradiances of 500 to 1000 W/m² and temperature
differences of 55.6 to 277.8 K (100 to 500 °F). Outside this table, the spline
returns the efficiency at its nearest edge, for instance 0.646 at 900 W/m² for
any temperature difference below 55.6 K, and 0.612 at 75 K for any irradiance
below 500 W/m².

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`DNI`
     - direct normal irradiance
     - W/m²
   * - :math:`h_i`, :math:`P_i`, :math:`T_i`
     - specific enthalpy, pressure and temperature of the fluid at the inlet of
       segment :math:`i`
     - J/kg, Pa, K
   * - :math:`L`, :math:`L_d`, :math:`W`
     - length of the collector, length of a segment, width of the aperture
     - m
   * - :math:`\dot m`
     - mass flow rate
     - kg/s
   * - :math:`n`
     - number of segments
     - –
   * - :math:`\dot Q`, :math:`\dot Q_i`, :math:`\dot Q_{sun,i}`
     - heat given to the fluid by the collector, by segment :math:`i`; solar
       power on the aperture of segment :math:`i`
     - W
   * - :math:`T_{amb}`
     - ambient temperature
     - K
   * - :math:`\eta_{coll}`
     - collector efficiency
     - –
   * - :math:`\theta`
     - incidence angle
     - rad

.. note::

   The document :download:`../../_static/pdf_files/ReadTheDocs_PTcollector.pdf`
   describes another calculation, in which an optical efficiency, the product
   of the transmittance of the glass envelope, the absorptivity of the
   receiver, the reflectivity of the mirror and a factor for other losses,
   multiplies the solar power, and the heat losses follow the semi-empirical
   correlation of :footcite:t:`dickes2015ptcheatlosses`. The class contains
   methods for this calculation, ``Q_dot_abs`` and ``heat_losses``, but
   ``solve`` does not call them in the current version.


Assumptions and range of validity
---------------------------------

- The collector operates in steady state.
- The fluid has no pressure drop.
- The efficiency of each segment is evaluated at the temperature of the fluid
  at the inlet of the segment and at the direct normal irradiance, before the
  factor :math:`\cos\theta`.
- The wind speed has no effect: ``v_wind`` is a required input, but ``solve``
  does not use it.

The model is valid in the range of the efficiency function supplied, which,
for the SopoNova MicroCSP table, covers 500 to 1000 W/m² and fluid
temperatures 55.6 to 277.8 K above the ambient.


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
   * - ``P_su``, ``T_su``
     - inlet pressure and temperature
     - Pa, K
   * - ``m_dot``
     - mass flow rate, :math:`\dot m`
     - kg/s
   * - ``T_amb``
     - ambient temperature, :math:`T_{amb}`
     - K
   * - ``DNI``
     - direct normal irradiance, :math:`DNI`
     - W/m²
   * - ``Theta``
     - incidence angle, :math:`\theta`
     - rad
   * - ``v_wind``
     - wind speed, not used by ``solve``
     - m/s
   * - **Parameters**
     -
     -
   * - ``coll_eff``
     - collector efficiency, a function of the irradiance and of
       :math:`T_i - T_{amb}`
     - –
   * - ``L``, ``W``
     - length of the collector, :math:`L`, and width of its aperture,
       :math:`W`
     - m
   * - ``n_disc``
     - number of segments, :math:`n`
     - –
   * - ``A``, ``A_r``, ``m``, ``L_f``, ``Tube_OD``, ``Tube_V``
     - area, reflective area, mass, focal length, outer diameter and volume of
       the tube; required but not used by ``solve``
     - SI
   * - ``alpha_r``, ``refl_m``, ``epsilon_r``, ``envel_tau``, ``eta_other``
     - optical properties of the PDF document; required but not used by
       ``solve``
     - –
   * - ``V_w_max_tr``, ``V_w_max_st``, ``Vdot_min``, ``Vdot_max``, ``T_f_min``, ``T_f_max``
     - operating limits of the collector; required but not used by ``solve``
     - SI
   * - ``a``
     - coefficients of the heat-loss correlation; required but not used by
       ``solve``
     - –
   * - **Outputs**
     -
     -
   * - ``ex``
     - outlet state
     - SI
   * - ``Q_dot``
     - heat given to the fluid, :math:`\dot Q`
     - W
   * - ``T``, ``h``, ``p``
     - temperature, specific enthalpy and pressure at the :math:`n + 1`
       boundaries of the segments
     - K, J/kg, Pa
   * - ``eta_coll``, ``Q_dot_abs_disc``
     - efficiency and heat given to the fluid in each segment
     - –, W

``solve`` runs only when all the parameters of the table are given; otherwise
it prints the missing ones and returns. In the current version,
``print_results`` stops with an ``AttributeError``.


Example
-------

The following example heats 0.6 kg/s of water at 5 bar and 100 °C in ten
SopoNova MicroCSP collectors in series (36.6 m), under a direct normal
irradiance of 900 W/m² at an incidence angle of 10°, with an ambient at
25 °C:

.. code-block:: python

   import numpy as np
   from labothappy.toolbox.geometries.solar.parabolictrough_geometry import PT_Collector_Geom
   from labothappy.component.solar.parabolic_trough_collector import PTCollector

   geom = PT_Collector_Geom()
   geom.set_parameters("Soponova_MicroCSP")

   pt = PTCollector()
   names = ["coll_eff", "W", "A", "A_r", "m", "L_f", "Tube_OD", "Tube_V", "alpha_r",
            "refl_m", "epsilon_r", "envel_tau", "eta_other", "V_w_max_tr", "V_w_max_st",
            "Vdot_min", "Vdot_max", "T_f_min", "T_f_max", "a"]
   pt.set_parameters(L=10*geom.L, n_disc=20, **{n: getattr(geom, n) for n in names})
   pt.set_inputs(fluid="Water", m_dot=0.6, P_su=5e5, T_su=373.15, T_amb=298.15,
                 DNI=900, Theta=10*np.pi/180, v_wind=5)
   pt.solve()

   pt.Q_dot                          # 31 370 W
   pt.ex.T                           # 385.53 K
   pt.eta_coll[0], pt.eta_coll[-1]   # 0.638, 0.633

Of the 49.4 kW that reach the aperture, the water receives 31.4 kW, and the
efficiency decreases along the collector as the water warms up. With one
segment instead of twenty, the heat is 31.50 kW. The file
``labothappy/component/examples/solar/parabolic_trough_collector_example.py``
studies the effect of the number of segments and sizes a solar field.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.solar.parabolic_trough_collector.PTCollector
