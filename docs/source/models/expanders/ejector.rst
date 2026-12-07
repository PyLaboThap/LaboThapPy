Ejector with constant efficiencies
==================================

``EjectorCstEff`` models a two-phase ejector, a device without moving parts in
which a high-pressure stream, the motive stream, accelerates in a nozzle and
draws in a low-pressure stream, the suction stream. The two streams mix in a
mixing section, and a diffuser, which is a duct of growing cross-section,
converts part of the kinetic energy of the mixture into a pressure rise. In a
transcritical CO₂ cycle, an ejector replaces the expansion valve and uses part
of the expansion work to raise the pressure of the vapour that leaves the
evaporator. The model represents the losses of the nozzles, of the mixing and
of the diffuser by constant efficiencies and a pressure recovery coefficient.
For given inlet states and flow rates of both streams, it computes the flow
sections of the ejector and the pressure and enthalpy at its outlet. The
reference given in the source code is :footcite:t:`liu2008ejector`. In the
current version, the module cannot be imported, as the warning below explains.


Equations
---------

The model treats the ejector as four sections, solved one after the other:
the motive nozzle (state mb at its outlet), the suction nozzle (state sb), the
mixing section (state mix) and the diffuser (state ex). The flow is
one-dimensional, so each quantity is uniform over a cross-section. Both
streams are of the same fluid, whose properties CoolProp computes.

Motive nozzle
~~~~~~~~~~~~~

The motive stream expands from its inlet state su,1 down to a pressure
:math:`P_{mb}`, with an isentropic efficiency :math:`\eta_m`, and converts its
enthalpy drop into velocity:

.. math::

   h_{mb} = h_{su,1} - \eta_m \, \left(h_{su,1} - h(P_{mb}, s_{su,1})\right)

   C_{mb} = \sqrt{2 \, (h_{su,1} - h_{mb})}

where :math:`h(P, s)` is the specific enthalpy of the fluid at pressure
:math:`P` and specific entropy :math:`s`, and :math:`C_{mb}` the velocity at
the nozzle outlet. The nozzle ends at its throat, where the flow is sonic,
which means that its velocity equals the local speed of sound :math:`a`. The
model therefore seeks the pressure :math:`P_{mb}` at which

.. math::

   C_{mb} = a(h_{mb}, P_{mb})

The search uses Brent's method between
:math:`1.01 \, P_{su,2}` and :math:`0.99 \, P_{su,1}`. In single phase, CoolProp
gives :math:`a`. In the two-phase region, the model uses the speed of sound of
a homogeneous equilibrium mixture, in which both phases move at the same
velocity and remain in thermal and mechanical equilibrium, with the expression
that the source code attributes to :footcite:t:`kornhauser1990ejector`:

.. math::

   a = \frac{1}{\rho_{mb}} \sqrt{\frac{h_g - h_f}{(v_g - v_f) \, h' - v' \, (h_g - h_f)}}

   h' = x \, h_g' + (1 - x) \, h_f' + (h_g - h_f) \, x'

   v' = x \, v_g' + (1 - x) \, v_f' + (v_g - v_f) \, x'

   x' = -\frac{x \, s_g' + (1 - x) \, s_f'}{s_g - s_f}

where the subscripts f and g denote the saturated liquid and the saturated
vapour at :math:`P_{mb}`, :math:`v` is a specific volume,
:math:`\rho_{mb}` the density of the mixture,
:math:`x = (h_{mb} - h_f)/(h_g - h_f)` its vapour quality, which is the mass
fraction of vapour, and the primes denote derivatives with respect to pressure.
The derivatives of the saturated properties follow the saturation curve, whose
slope comes from the Clausius-Clapeyron relation, and the derivatives
:math:`h'`, :math:`v'` and :math:`x'` of the mixture are taken at constant
entropy. For CO₂ at 40 and 60 bar and vapour qualities from 0.05 to 0.6, this
expression gives speeds of sound 3.6 to 5.6 % below the value
:math:`v \sqrt{-(\partial P / \partial v)_s}` obtained by differentiating the
specific volume from CoolProp at constant entropy.

Suction nozzle
~~~~~~~~~~~~~~

The suction stream expands in the same way from its inlet state su,2 to a
pressure :math:`P_{sb}`, with an isentropic efficiency :math:`\eta_s`:

.. math::

   h_{sb} = h_{su,2} - \eta_s \, \left(h_{su,2} - h(P_{sb}, s_{su,2})\right)

   C_{sb} = \sqrt{2 \, (h_{su,2} - h_{sb})}

Each stream then occupies the cross-section that its mass flow rate requires:

.. math::

   A_{mb} = \frac{\dot m_1}{\rho_{mb} \, C_{mb}}, \qquad
   A_{sb} = \frac{\dot m_2}{\rho_{sb} \, C_{sb}}

where :math:`\dot m_1` and :math:`\dot m_2` are the mass flow rates of the
motive and the suction streams, and :math:`\rho_{sb}` the density at
:math:`(h_{sb}, P_{sb})`. The pressure :math:`P_{sb}` is the one at which a
mixture of the two streams at :math:`P_{sb}`, moving at their mass-averaged
velocity and keeping their total enthalpy, fits into the sum of these two
sections:

.. math::

   \bar C = \frac{C_{mb} + \omega \, C_{sb}}{1 + \omega},
   \qquad \omega = \frac{\dot m_2}{\dot m_1}

   \bar h = \frac{h_{su,1} + \omega \, h_{su,2}}{1 + \omega} - \frac{\bar C^2}{2}

   \frac{\dot m_1 + \dot m_2}{\rho(\bar h, P_{sb}) \, \bar C} = A_{mb} + A_{sb}

where :math:`\omega` is the entrainment ratio, :math:`\bar C` and
:math:`\bar h` the velocity and the specific enthalpy of this mixture, and
:math:`\rho(\bar h, P_{sb})` its density. The model seeks :math:`P_{sb}` by
Brent's method between the triple-point pressure of the fluid and
:math:`0.999 \, P_{su,2}`.

Mixing section
~~~~~~~~~~~~~~

The two streams enter a mixing section of area
:math:`A_{mix} = A_{mb} + A_{sb}`, the motive stream at the pressure
:math:`P_{mb}` of its throat and the suction stream at :math:`P_{sb}`. The
mass, momentum and energy balances of this section give the state of the
mixture at its end:

.. math::

   \rho_{mix} = \frac{\dot m_1 + \dot m_2}{A_{mix} \, C_{mix}}

   P_{mix} = \frac{P_{mb} \, A_{mb} + P_{sb} \, A_{sb}
             + \eta_{mix} \, (\dot m_1 \, C_{mb} + \dot m_2 \, C_{sb})}{A_{mix}}
             - \rho_{mix} \, C_{mix}^2

   h_{mix} = h_{0,mix} - \frac{C_{mix}^2}{2}

   h_{0,mix} = \frac{\dot m_1 \, h_{su,1} + \dot m_2 \, h_{su,2}}{\dot m_1 + \dot m_2}

where :math:`C_{mix}`, :math:`\rho_{mix}`, :math:`P_{mix}` and
:math:`h_{mix}` are the velocity, the density, the pressure and the specific
enthalpy of the mixture, :math:`h_{0,mix}` the total specific enthalpy of the
inlet streams, which is the sum of the specific enthalpy and the kinetic
energy per unit mass, and :math:`\eta_{mix}` the efficiency of the mixing,
which scales the momentum that the two streams bring into the section. The
model seeks the velocity :math:`C_{mix}` at which the specific enthalpy that
CoolProp gives at :math:`(\rho_{mix}, P_{mix})` equals :math:`h_{mix}`. It uses
Brent's method between a lower bound and :math:`C_{mb}`; the lower bound
starts at 1 m/s and rises by 1 m/s until the interval contains a root.

Diffuser
~~~~~~~~

The diffuser raises the pressure by a share :math:`K_t` of the dynamic
pressure of the mixture, which is its kinetic energy per unit volume, and the
outlet enthalpy follows from the efficiency :math:`\eta_d` of the diffuser:

.. math::

   P_{ex} = P_{mix} + K_t \, \frac{\rho_{mix} \, C_{mix}^2}{2}

   h_{ex} = h_{mix} + \frac{C_{mix}^2}{2 \, \eta_d}

where :math:`K_t` is the pressure recovery coefficient, which is the ratio of
the pressure rise in the diffuser to the dynamic pressure at its inlet. The
outlet mass flow rate is :math:`\dot m_1 + \dot m_2`. The model finally
computes the outlet area :math:`A_d` of a diffuser that would reach
:math:`K_t`, from a relation for two-phase flow that the source code
attributes to :footcite:t:`owen1992diffusing`:

.. math::

   K_t = 2 \, \frac{A_{mix}}{A_d} \left(1 - \frac{A_{mix}}{A_d}\right)
         \frac{\rho_{mix}}{\rho_f \, (1 - \alpha)^2}

where :math:`\rho_f` is the density of the saturated liquid at
:math:`P_{mix}` and :math:`\alpha` the void fraction of the mixture, which is
the share of the flow cross-section occupied by vapour. The model seeks
:math:`A_d` between :math:`A_{mix}` and :math:`A_{mix}/\sqrt{0.2}`. The area
:math:`A_d` enters neither the outlet pressure nor the outlet enthalpy.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`A_{mb}`, :math:`A_{sb}`
     - flow sections of the motive and the suction streams
     - m²
   * - :math:`A_{mix}`, :math:`A_d`
     - area of the mixing section, outlet area of the diffuser
     - m²
   * - :math:`a`
     - speed of sound
     - m/s
   * - :math:`C_{mb}`, :math:`C_{sb}`, :math:`C_{mix}`
     - velocities of the motive stream, of the suction stream and of the mixture
     - m/s
   * - :math:`\bar C`, :math:`\bar h`
     - mass-averaged velocity and specific enthalpy of the two streams at :math:`P_{sb}`
     - m/s, J/kg
   * - :math:`h`, :math:`s`, :math:`\rho`, :math:`P`, :math:`v`
     - specific enthalpy, specific entropy, density, pressure, specific volume
     - SI
   * - :math:`h_{0,mix}`
     - total specific enthalpy of the inlet streams
     - J/kg
   * - :math:`K_t`
     - pressure recovery coefficient of the diffuser
     - –
   * - :math:`\dot m_1`, :math:`\dot m_2`
     - mass flow rates of the motive and the suction streams
     - kg/s
   * - :math:`x`
     - vapour quality
     - –
   * - :math:`\alpha`
     - void fraction
     - –
   * - :math:`\eta_m`, :math:`\eta_s`
     - isentropic efficiencies of the motive and the suction nozzles
     - –
   * - :math:`\eta_{mix}`, :math:`\eta_d`
     - efficiencies of the mixing section and of the diffuser
     - –
   * - :math:`\omega`
     - entrainment ratio, :math:`\dot m_2 / \dot m_1`
     - –


Assumptions and range of validity
---------------------------------

- The ejector operates in steady state.
- The ejector exchanges neither heat nor work with its surroundings.
- The flow is one-dimensional in each section.
- The two streams are of the same fluid; the model takes the properties of the
  motive fluid.
- The motive stream leaves its nozzle at the throat and enters the mixing
  section at the throat pressure, without expanding further in a divergent
  part.
- The two-phase flow is homogeneous and at equilibrium where the speed of
  sound is computed.
- The efficiencies and the pressure recovery coefficient are the same at all
  operating conditions.

The reference of the model and the example of the library concern
transcritical CO₂ ejectors, whose motive stream enters above the critical
pressure and becomes two-phase in the nozzle, and whose suction stream enters
as vapour.

.. warning::

   The current version has five problems.

   - The module imports ``void_fraction`` from
     ``labothappy.correlations.properties.void_fraction``, a module that no
     longer exists, so importing ``EjectorCstEff`` raises a
     ``ModuleNotFoundError``. The numbers on this page were obtained with that
     function restored, outside the library, from an earlier version of the
     library. The function enters only the diffuser area :math:`A_d`.
   - Energy is not conserved in the diffuser. An adiabatic ejector that
     exchanges no work leaves the total enthalpy unchanged, whereas the outlet
     enthalpy of the model exceeds :math:`h_{0,mix}` by
     :math:`(1/\eta_d - 1) \, C_{mix}^2/2`. In the example below, this excess
     is 372 J/kg, so the ejector adds 93 W to the flow.
   - In the example below, the motive nozzle has no sonic point. The speed of
     sound falls from 163 m/s in the liquid to 78 m/s in the two-phase
     mixture at the saturation line, where the velocity is 90 m/s. The
     difference :math:`C_{mb} - a` therefore changes sign without passing
     through zero, and the search returns the pressure at which the expansion
     reaches saturation.
   - The diffuser area is sought with an absolute tolerance of 10⁻⁵ m², which
     is half the area itself. In the example below, :math:`A_d` comes out
     equal to :math:`A_{mix}`, 20.4 mm², where the relation for :math:`K_t`
     is not satisfied; its root lies at 20.8 mm².
   - The methods ``print_results`` and ``print_states_connectors`` refer to
     connectors that the class does not have (``W`` and ``su``) and raise an
     ``AttributeError``.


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
   * - ``fluid_su_1``, ``fluid_su_2``
     - working fluid of the motive and the suction streams, by its CoolProp
       name (the same for both)
     - –
   * - ``P_su_1``, ``P_su_2``
     - inlet pressures of the motive and the suction streams
     - Pa
   * - ``T_su_1``, ``T_su_2``
     - inlet temperatures, or the specific enthalpies ``h_su_1``, ``h_su_2``
     - K or J/kg
   * - ``m_dot_su_1``, ``m_dot_su_2``
     - mass flow rates :math:`\dot m_1` and :math:`\dot m_2`
     - kg/s
   * - **Parameters**
     -
     -
   * - ``eta_m``
     - isentropic efficiency of the motive nozzle, :math:`\eta_m`
     - –
   * - ``eta_s``
     - isentropic efficiency of the suction nozzle, :math:`\eta_s`
     - –
   * - ``eta_mix``
     - efficiency of the mixing section, :math:`\eta_{mix}`
     - –
   * - ``eta_d``
     - efficiency of the diffuser, :math:`\eta_d`
     - –
   * - ``C_t``
     - pressure recovery coefficient of the diffuser, :math:`K_t`
     - –
   * - **Outputs**
     -
     -
   * - ``ex``
     - outlet state, including the computed outlet pressure ``ex.p``
     - SI
   * - ``P_b_sonic``, ``P_b_suction``
     - :math:`P_{mb}` and :math:`P_{sb}`
     - Pa
   * - ``P_mix``, ``v_mix``
     - :math:`P_{mix}` and :math:`C_{mix}`
     - Pa, m/s
   * - ``x_mix``
     - vapour quality of the mixture, or −1 in single phase
     - –
   * - ``params["A_mb"]``, ``params["A_sb"]``, ``params["A_mix"]``
     - :math:`A_{mb}`, :math:`A_{sb}`, :math:`A_{mix}`
     - m²
   * - ``params["A_d"]``
     - :math:`A_d`, or ``None`` when its search fails
     - m²
   * - ``params["w"]``
     - entrainment ratio :math:`\omega`
     - –

The model has no default values, so the five parameters must all be given.


Example
-------

The following example, taken from the example script of the library, feeds
the ejector with 0.18 kg/s of CO₂ at 100 bar and 313.15 K as motive stream and
0.07 kg/s of CO₂ at 39 bar and 288.15 K as suction stream:

.. code-block:: python

   from labothappy.component.expander.ejector_csteff import EjectorCstEff

   ej = EjectorCstEff()
   ej.set_inputs(fluid_su_1="CO2", P_su_1=100e5, T_su_1=313.15, m_dot_su_1=0.18,
                 fluid_su_2="CO2", P_su_2=39e5, T_su_2=288.15, m_dot_su_2=0.07)
   ej.set_parameters(eta_m=0.9, eta_s=0.8, eta_mix=0.8, eta_d=0.85, C_t=0.7)
   ej.solve()

   ej.P_b_sonic         # 7.275e6 Pa
   ej.P_b_suction       # 3.786e6 Pa
   ej.ex.p              # 4.621e6 Pa
   ej.ex.T              # 284.2 K
   ej.params["A_mix"]   # 2.04e-5 m²

The ejector raises the pressure of the suction stream from 39 bar to 46.2 bar,
and the outlet is a two-phase mixture of vapour quality 0.63. These numbers
were obtained with the missing function restored (see the warning above). The
file ``labothappy/component/examples/expander/ejector_csteff_example.py``
gives the script.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.expander.ejector_csteff.EjectorCstEff
