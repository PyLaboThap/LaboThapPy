Semi-empirical model
====================

``ExpanderSE`` describes a volumetric expander, such as a scroll or a screw
expander, by the physical processes that degrade its performance: a pressure
drop at the supply, heat transfers between the fluid and the machine, internal
leakage, a built-in volume ratio that rarely matches the pressure ratio imposed
by the cycle, and mechanical losses. Each process depends on one or two
parameters, which are fitted on measurements of the expander
:footcite:p:`lemort2008thesis,lemort2009scroll`. Once fitted, the model
reproduces the performance of the expander over the range of conditions
covered by the measurements, including at part load, where a constant
efficiency would no longer hold. In the current version, the pressure drop and
the heat transfer at the supply do not change the state at which the
expansion starts, as the warnings below explain.


Equations
---------

The model follows the fluid through a sequence of fictitious processes, from
the supply state (su) to the exhaust state (ex). A single isothermal wall at
temperature :math:`T_w` represents the metal mass of the expander. This wall
receives the mechanical losses and exchanges heat with the fluid and with the
ambient.

Pressure drop at the supply
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The fluid first flows through an equivalent nozzle of diameter
:math:`d_{su1}`, without exchanging heat or work, so that
:math:`h_{su1} = h_{su}`. The pressure :math:`P_{su1}` after this nozzle is
the pressure at its throat, where the fluid has converted part of its enthalpy
into kinetic energy, which is then dissipated:

.. math::

   C_{su} = \frac{\dot m}{\rho_{su} \, \pi d_{su1}^2 / 4}

   h_{thr,su} = \max\left(h_{su} - \frac{C_{su}^2}{2}, \; h_{ex,is}\right)

   P_{su1} = \max\left(P(h_{thr,su}, s_{su}), \; P_{ex} + 1\ \mathrm{Pa}\right)

where :math:`C_{su}` is the velocity at the throat, computed with the density
:math:`\rho_{su}` at the supply, :math:`\dot m` the mass flow rate,
:math:`h_{thr,su}` the specific enthalpy at the throat, :math:`h_{ex,is}` the
specific enthalpy at the end of an isentropic expansion from the supply state
to the exhaust pressure :math:`P_{ex}`, and :math:`P(h, s)` the pressure of
the fluid at specific enthalpy :math:`h` and specific entropy :math:`s`. A
diameter :math:`d_{su1}` equal to zero, its default value, stands for no
pressure drop, and the model then sets :math:`P_{su1} = P_{su}`. This default
therefore leaves no pressure undetermined.

Heat transfer at the supply
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The fluid then gives heat to the wall, through a heat exchanger whose
conductance varies with the mass flow rate:

.. math::

   \dot Q_{su} = \max\left(0, \; \varepsilon_{su} \, \dot m \, c_{p,su1} \, (T_{su1} - T_w)\right)

   \varepsilon_{su} = 1 - \exp\left(-\frac{AU_{su}}{\dot m \, c_{p,su1}}\right)

   AU_{su} = AU_{su,n} \left(\frac{\dot m}{\dot m_n}\right)^{0.8}

where :math:`\dot Q_{su}` is the heat flow rate from the fluid to the wall,
:math:`\varepsilon_{su}` the effectiveness of this exchange,
:math:`T_{su1}` and :math:`c_{p,su1}` the temperature and the specific heat
capacity at constant pressure of the fluid at state su1, and
:math:`AU_{su,n}` the heat transfer conductance at the nominal mass flow rate
:math:`\dot m_n`. The exponent 0.8 expresses how a convective heat transfer
coefficient grows with the flow rate. A heat flow from the wall to the fluid
is set to zero.

The code computes the state su2 that results from this cooling, but then
replaces it by the supply state (:math:`h_{su2} = h_{su}`,
:math:`\rho_{su2} = \rho_{su}`, :math:`s_{su2} = s_{su}`). The leakage and the
expansion described below therefore start from the supply state, and the
pressure drop and the heat transfer at the supply enter only the critical
pressure of the leakage and the energy balance of the wall.

Internal leakage
~~~~~~~~~~~~~~~~

Part of the fluid bypasses the expansion chambers and flows from the supply to
the exhaust through an equivalent nozzle of area :math:`A_{leak}`:

.. math::

   \dot m_{leak} = A_{leak} \, \rho_{thr,leak} \, \sqrt{2 \, (h_{su} - h_{thr,leak})}

where the throat state (thr,leak) results from an isentropic expansion of the
supply fluid down to the larger of the exhaust pressure :math:`P_{ex}` and the
critical pressure
:math:`P_{su1} \left(2/(\gamma+1)\right)^{\gamma/(\gamma-1)}`, at which the
flow chokes, which means that it reaches the speed of sound at the throat. In
these expressions, :math:`\rho_{thr,leak}` and :math:`h_{thr,leak}` are the
density and the specific enthalpy at the throat, and
:math:`\gamma = c_{p,su1}/c_{v,su1}` is the ratio of the specific heat
capacities of the fluid at state su1.

Suction
~~~~~~~

The rest of the flow fills the expansion chambers, which displace their swept
volume :math:`V_s` at each revolution:

.. math::

   \dot m_{in} = \rho_{su} \, V_s \, \frac{N_{rot}}{60}

   \dot m = \dot m_{in} + \dot m_{leak}

where :math:`\dot m_{in}` is the mass flow rate that passes through the
chambers and :math:`N_{rot}` the rotational speed in rpm.

Internal expansion
~~~~~~~~~~~~~~~~~~

The fluid in the chambers expands isentropically until its volume has
increased by the built-in volume ratio :math:`r_{v,in}`, and then at constant
volume, when the chamber opens to the exhaust, until it reaches the exhaust
pressure:

.. math::

   \rho_{in} = \frac{\rho_{su}}{r_{v,in}}, \qquad s_{in} = s_{su}

   w_{in} = (h_{su} - h_{in}) + \frac{P_{in} - P_{ex}}{\rho_{in}}

   h_{ex2} = h_{su} - w_{in}

   \dot W_{in} = \dot m_{in} \, w_{in}

where :math:`\rho_{in}`, :math:`s_{in}`, :math:`P_{in}` and :math:`h_{in}`
describe the fluid at the end of the isentropic expansion, :math:`w_{in}` is
the specific internal work, :math:`h_{ex2}` the specific enthalpy in the
chamber once it has opened to the exhaust, and :math:`\dot W_{in}` the
internal power. The second term of :math:`w_{in}` is positive when the
built-in volume ratio is too small for the pressure ratio (under-expansion)
and negative when it is too large (over-expansion). In both cases the work is
smaller than the work of an isentropic expansion to :math:`P_{ex}`.

Mixing at the exhaust
~~~~~~~~~~~~~~~~~~~~~

The leakage flow, still at the supply enthalpy, mixes adiabatically with the
flow that leaves the chambers (state ex1):

.. math::

   h_{ex1} = \frac{\dot m_{in} \, h_{ex2} + \dot m_{leak} \, h_{su}}{\dot m}

The code bounds :math:`h_{ex1}` between :math:`h_{ex2}` and :math:`h_{su}`.
Once the mass balance is solved, the mixture lies between these two values,
so the bounds act only during the iterations.

Heat transfer at the exhaust
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The wall heats the fluid before it leaves the expander, in the same way as at
the supply:

.. math::

   \dot Q_{ex} = \max\left(0, \; \varepsilon_{ex} \, \dot m \, c_{p,ex1} \, (T_w - T_{ex1})\right)

   AU_{ex} = AU_{ex,n} \left(\frac{\dot m}{\dot m_n}\right)^{0.8}

   h_{ex} = h_{ex1} + \frac{\dot Q_{ex}}{\dot m}

where :math:`\dot Q_{ex}` is the heat flow rate from the wall to the fluid,
:math:`T_{ex1}` and :math:`c_{p,ex1}` the temperature and the specific heat
capacity of the fluid at state ex1, at the exhaust pressure, and
:math:`\varepsilon_{ex}` follows from :math:`AU_{ex}` by the same expression as
:math:`\varepsilon_{su}`.

Power and wall balance
~~~~~~~~~~~~~~~~~~~~~~

The power produced by the expander is the internal power minus the mechanical
losses, which consist of a term proportional to the internal power, a constant
term and a friction torque:

.. math::

   \dot W = \dot W_{in} - \dot W_{loss}

   \dot W_{loss} = \alpha \, \dot W_{in} + \dot W_{loss,0}
                  + 2\pi \, C_{loss} \, \frac{N_{rot}}{60}

The mechanical losses heat the wall, which also receives heat from the fluid
at the supply and gives heat to the fluid at the exhaust and to the ambient:

.. math::

   \dot Q_{su} + \dot W_{loss} = \dot Q_{ex} + \dot Q_{amb}

   \dot Q_{amb} = AU_{amb} \, (T_w - T_{amb})

where :math:`\dot Q_{amb}` is the heat flow rate lost to the ambient,
:math:`T_{amb}` the ambient temperature and :math:`AU_{amb}` the heat transfer
conductance between the wall and the ambient.

Solution and performance indicators
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The parameter ``mode`` selects which two of the exhaust pressure, the
rotational speed and the mass flow rate are imposed. With ``mode="P_N"``, the
exhaust pressure and the speed are imposed, and the model solves the equations
above for the mass flow rate and the wall temperature. With ``mode="P_M"``, the
exhaust pressure and the mass flow rate are imposed; the model solves the wall
balance for the wall temperature, and the suction equation gives the
rotational speed, :math:`N_{rot} = 60 \, (\dot m - \dot m_{leak}) / (\rho_{su} V_s)`.
With ``mode="M_N"``, the mass flow rate and the speed are imposed, and the
model solves for the exhaust pressure, bounded between :math:`P_{su}/10` and
:math:`P_{su}`, and the wall temperature. In each mode, ``scipy.optimize.fsolve``
starts from several initial guesses until the norm of the relative residuals
of the wall balance and of the mass balance falls below :math:`10^{-4}`.

The model then reports the isentropic efficiency and the volumetric efficiency,

.. math::

   \varepsilon_{is} = \frac{\dot W}{\dot m \, (h_{su} - h_{ex,is})}

   \varepsilon_{v} = \frac{\dot m}{\rho_{su} \, V_s \, N_{rot}/60}

where :math:`\varepsilon_v`, often called the filling factor of an expander,
exceeds 1 when part of the flow leaks past the chambers. The model also
estimates the mass of fluid in the expander, the charge, as the mean of the
supply and exhaust densities times the internal volume :math:`V`.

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
   * - :math:`C_{su}`
     - velocity at the throat of the supply nozzle
     - m/s
   * - :math:`c_p`, :math:`c_v`
     - specific heat capacities at constant pressure and at constant volume
     - J/(kg K)
   * - :math:`d_{su1}`
     - diameter of the equivalent supply nozzle
     - m
   * - :math:`h`, :math:`s`, :math:`\rho`, :math:`P`, :math:`T`
     - specific enthalpy, specific entropy, density, pressure, temperature
     - SI
   * - :math:`\dot m`, :math:`\dot m_n`
     - mass flow rate, nominal mass flow rate
     - kg/s
   * - :math:`\dot m_{in}`, :math:`\dot m_{leak}`
     - flow rate through the chambers, leakage flow rate
     - kg/s
   * - :math:`N_{rot}`
     - rotational speed
     - rpm
   * - :math:`\dot Q_{su}`, :math:`\dot Q_{ex}`, :math:`\dot Q_{amb}`
     - heat flow rates at the supply, at the exhaust and to the ambient
     - W
   * - :math:`r_{v,in}`
     - built-in volume ratio
     - –
   * - :math:`T_w`
     - temperature of the fictitious wall
     - K
   * - :math:`V_s`, :math:`V`
     - swept volume per revolution, internal volume
     - m³
   * - :math:`\dot W`, :math:`\dot W_{in}`
     - power produced, internal power
     - W
   * - :math:`\dot W_{loss}`, :math:`\dot W_{loss,0}`
     - mechanical losses, constant part of the losses
     - W
   * - :math:`w_{in}`
     - specific internal work
     - J/kg
   * - :math:`\alpha`
     - share of the internal power lost mechanically
     - –
   * - :math:`\gamma`
     - ratio of the specific heat capacities, :math:`c_p/c_v`
     - –
   * - :math:`\varepsilon_{su}`, :math:`\varepsilon_{ex}`
     - effectiveness of the heat transfers at the supply and at the exhaust
     - –
   * - :math:`\varepsilon_{is}`, :math:`\varepsilon_v`
     - isentropic and volumetric efficiencies
     - –


Assumptions and range of validity
---------------------------------

- The expander operates in steady state.
- The fluid enters as vapour; the model prints a warning otherwise.
- A single wall temperature represents the whole machine.
- The heat transfer conductances vary with the mass flow rate to the power 0.8.
- The leakage and the expansion start from the supply state, so that the
  supply pressure drop and the supply heat transfer do not act on them.

The model is valid in the range of operating conditions covered by the
measurements on which its parameters were fitted. It applies to volumetric
expanders with a fixed built-in volume ratio, such as scroll and screw
expanders.

.. warning::

   In the current version, the code replaces the state su2 by the supply state
   before the expansion, as described above. Two consequences follow. First,
   the diameter ``d_su1`` and the conductance ``AU_su_n`` change neither the
   mass flow rate, nor the power, nor the isentropic efficiency. In the example
   below, ``d_su1`` = 6.32 mm gives a supply pressure drop of 2.9 bar, which
   brings :math:`P_{su1}` down to 1 Pa above the exhaust pressure, yet the
   power stays at 2491 W, the value it takes without pressure drop
   (``d_su1 = 0``). Second, the heat flow rate :math:`\dot Q_{su}` that the
   fluid gives to the wall is never removed from the fluid, so energy is not
   conserved. The power plus the heat lost to the ambient exceeds the enthalpy
   drop of the fluid, :math:`\dot m \, (h_{su} - h_{ex})`, by
   :math:`\dot Q_{su}`, which is 14.1 W in the example (20.0 W with
   ``d_su1 = 0``). With ``AU_su_n = 0``, the balance closes.

.. warning::

   With ``mode="M_N"``, only the leakage flow rate links the exhaust pressure
   to the imposed mass flow rate, because the flow rate through the chambers
   does not depend on :math:`P_{ex}`. When the leakage is choked, it does not
   depend on :math:`P_{ex}` either, so the exhaust pressure is undetermined,
   and the solver reports convergence at its lower bound :math:`P_{su}/10`.
   With the parameters of the example, ``A_leak`` = 5×10⁻⁶ m² and
   ``d_su1 = 0``, a run with ``mode="P_N"`` at :math:`P_{ex}` = 1.1 bar gives
   0.1537 kg/s, and a run with ``mode="M_N"`` at this flow rate and the same
   speed returns :math:`P_{ex}` = 0.4 bar. A mass flow rate below
   :math:`\dot m_{in}` has no solution, and the model then ends unsolved; this
   happens in the third case of the example script, which imposes 0.1 kg/s at
   8055 rpm, where :math:`\dot m_{in}` is 0.195 kg/s.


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
     - exhaust pressure, if ``mode`` is ``"P_N"`` or ``"P_M"``
     - Pa
   * - ``N_rot``
     - rotational speed, if ``mode`` is ``"P_N"`` or ``"M_N"``
     - rpm
   * - ``m_dot``
     - mass flow rate, if ``mode`` is ``"P_M"`` or ``"M_N"``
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
   * - ``d_su1``
     - :math:`d_{su1}`, see the first warning above (default 0, no pressure drop)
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
     - :math:`V_s` (default 10⁻³)
     - m³
   * - ``V``
     - internal volume, used only to estimate the charge (default 0.015)
     - m³
   * - ``mode``
     - ``"P_N"``, ``"P_M"`` or ``"M_N"``, the two imposed quantities among
       exhaust pressure (P), mass flow rate (M) and rotational speed (N)
     - –
   * - **Outputs**
     -
     -
   * - ``ex``
     - exhaust state, including the computed ``ex.p`` if ``mode="M_N"``
     - SI
   * - ``W.W_dot``
     - power produced, :math:`\dot W`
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
   * - ``DP_su``
     - supply pressure drop :math:`P_{su} - P_{su1}`, if ``d_su1`` is positive
     - Pa
   * - ``charge``
     - mass of fluid in the expander, mean density times ``V``
     - kg

Parameters that are not given take their default value, which neglects the
corresponding effect where possible. The parameter ``mode`` must be given
nevertheless, because the model reads it to list the required inputs before
it applies the defaults; a missing ``mode`` raises a ``KeyError``.


Example
-------

The following example imposes a rotational speed of 6000 rpm on an expander
that expands R1233zd(E) from 4 bar and 343.15 K to 1.1 bar, with the
parameters of the example script of the library:

.. code-block:: python

   from labothappy.component.expander.expander_semi_empirical import ExpanderSE

   exp = ExpanderSE()
   exp.set_parameters(AU_amb=8.34, AU_su_n=0.667, AU_ex_n=32.1, d_su1=6.32e-3, m_dot_n=0.1,
                      A_leak=1e-10, W_dot_loss_0=0.819, alpha=0.078, C_loss=0.468,
                      rv_in=1.7, V_s=7.12e-5, mode="P_N")
   exp.set_inputs(fluid="R1233zd(E)", P_su=4e5, T_su=343.15, P_ex=1.1e5,
                  N_rot=6000, T_amb=293)
   exp.solve()

   exp.m_dot         # 0.1450 kg/s
   exp.W.W_dot       # 2491 W
   exp.ex.T          # 314.6 K
   exp.epsilon_is    # 0.689

The file
``labothappy/component/examples/expander/expander_semi_empirical_example.py``
gives the complete script, with one case for each mode.


Validation
----------

:footcite:t:`lemort2009scroll` identified the parameters of this model on
measurements of an open-drive, oil-free scroll expander integrated into an
organic Rankine cycle working with HCFC-123. Their model predicted the mass
flow rate within 2 %, the shaft power within 5 % and the discharge temperature
within 3 K. In their analysis, the supply pressure drop was one of the main
losses of that expander, whereas in the current version of ``ExpanderSE`` it
does not act on the expansion (see the first warning above). The parameters of
a given expander must be fitted again on measurements of that expander.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.expander.expander_semi_empirical.ExpanderSE
