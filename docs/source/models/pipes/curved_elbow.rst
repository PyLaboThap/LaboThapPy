Curved elbow
============

``CurvedElbow`` computes the local pressure loss in a bend of constant
diameter, which is the pressure drop caused by the change of direction of the
flow, and the mass of fluid that the bend contains. The loss coefficient
depends on the bend angle, on the ratio of the radius of curvature to the
diameter and on the Reynolds number, through the correlations of
:footcite:t:`idelchik1986handbook` as implemented in the curved-bend model of
the Modelica Fluid.Dissipation library, which the code ports. The bend
exchanges no heat, so the outlet enthalpy equals the inlet enthalpy.


Equations
---------

Pressure drop
~~~~~~~~~~~~~

The pressure drop is a loss coefficient times the dynamic pressure of the
flow:

.. math::

   \Delta P = \zeta \, \frac{\rho v^2}{2}, \qquad
   v = \frac{\dot m}{\rho A}, \qquad A = \frac{\pi D^2}{4},
   \qquad Re = \frac{\rho v D}{\mu}

   P_{ex} = P_{su} - \Delta P, \qquad h_{ex} = h_{su}

where :math:`\zeta` is the loss coefficient, :math:`\rho` and :math:`\mu` the
density and the dynamic viscosity of the fluid at the inlet, :math:`v` its mean
velocity, :math:`\dot m` the mass flow rate, :math:`D` the inner diameter,
:math:`A` the cross-section, :math:`Re` the Reynolds number, and :math:`P` and
:math:`h` the pressure and the specific enthalpy at the inlet (su) and at the
outlet (ex). When the fluid enters as a two-phase mixture, :math:`\rho` is the
mixture density :math:`\rho_m` defined in :doc:`straight_pipe`, and :math:`\mu`
the viscosity of the saturated liquid.

Loss coefficient
~~~~~~~~~~~~~~~~

Three coefficients describe the geometry of the bend:

.. math::

   A_1 = 0.95 \sin^2\frac{\delta}{2} + 2.05 \sin^4\frac{\delta}{2}

   B_1 = 0.21 \left( \frac{R_0}{D} \right)^{-0.5} \;\text{if}\; \frac{R_0}{D} \geq 1,
   \qquad
   B_1 = 0.21 \left( \frac{R_0}{D} \right)^{-2.5} \;\text{otherwise}

where :math:`\delta` is the bend angle and :math:`R_0` the radius of curvature
of the centreline of the bend. The coefficient :math:`A_2` of the laminar term
takes the value 600 for :math:`R_0/D > 2`, 1000 for :math:`1 < R_0/D \leq 2`,
3000 for :math:`0.7 < R_0/D \leq 1`, 6000 for :math:`0.55 < R_0/D \leq 0.7`
and 4000 below.

In the current version, the loss coefficient that the code computes is

.. math::

   \zeta = C_F \, \zeta_{loc}

   \zeta_{loc} = A_1 B_1 \;\text{if}\; Re < 3 \cdot 10^5, \qquad
   \zeta_{loc} = A_1 B_1 + \frac{A_2}{Re} \;\text{otherwise}

   C_F = 1 + s \, \min\left( 1.4, \; \frac{f \, R_0 \, \delta}{D \, \zeta_{loc}} \right)

where :math:`\zeta_{loc}` is the loss coefficient due to the change of
direction, :math:`C_F` a correction for the wall friction along the arc of
length :math:`R_0 \delta`, :math:`f` the Swamee-Jain friction factor of a
straight pipe (see :doc:`straight_pipe`) and :math:`s` a weight between 0 and
1. The weight is zero for :math:`Re \geq Re_{tr}`, and
:math:`s = t^2 (3 - 2t)` with :math:`t = (Re_{tr} - Re)/(6500 - Re)` below,
where

.. math::

   Re_{tr} = \min\left( 6500, \; 754 \exp \frac{0.0065}{\max(K/D, \, 0.007)} \right)

is the Reynolds number of the transition from the laminar regime, which
equals 1908 for a relative roughness :math:`K/D` below 0.007, :math:`K` being
the absolute roughness of the wall.

.. warning::

   The comments of the code describe a coefficient that blends, as the
   Reynolds number increases, a laminar value :math:`A_2/Re + A_1 B_1` below
   :math:`Re_{tr}`, a value :math:`k_{Re} A_1 B_1` between
   :math:`4 \cdot 10^4` and :math:`3 \cdot 10^5`, where
   :math:`k_{Re} = 11.5 \, Re^{-0.19}` for :math:`R_0/D > 0.7`, and
   :math:`A_1 B_1` above :math:`3 \cdot 10^5`, with the friction correction
   active in turbulent flow only. The blending function
   ``stepsmoother(x0, x1, x)`` takes the variable as its last argument, but
   ``compute_zeta_LOC`` and ``compute_cf_fri`` pass the Reynolds number as the
   first one. The result is the coefficient written above: :math:`\zeta_{loc}`
   does not depend on the Reynolds number below :math:`3 \cdot 10^5`, the
   factor :math:`k_{Re}` never applies, and the friction correction, hence the
   roughness, acts only in laminar flow. For the bend of the example below
   (:math:`Re` = 14 900, :math:`k_{Re}` = 1.85), :math:`\zeta` = 0.147 and
   :math:`\Delta P` = 119 Pa; with the Reynolds number passed as the variable
   of the three blending functions, :math:`\zeta` would be 0.317 and
   :math:`\Delta P` 258 Pa.

Charge
~~~~~~

The charge is the mass of fluid in the bend, whose volume is the cross-section
times the length of the arc:

.. math::

   m_{ch} = A \, R_0 \, \delta \, \frac{\rho_{su} + \rho_{ex}}{2}
   \quad \text{(single phase)}, \qquad
   m_{ch} = A \, R_0 \, \delta \, \rho_m \quad \text{(two phases)}

where :math:`\rho_{su}` and :math:`\rho_{ex}` are the densities at the inlet
and at the outlet.

.. warning::

   In two-phase flow, :math:`\rho_m` is lower than the homogeneous density
   :math:`\left[x/\rho_v + (1-x)/\rho_l\right]^{-1}`, which is the density of
   a mixture whose phases move at the same velocity, for the reason given in
   the warning of :doc:`straight_pipe`. For R410A at 4 bar, the homogeneous
   density is 1.11 times :math:`\rho_m` at a quality :math:`x` of 0.9 and 3.15
   times at 0.3. The pressure drop, :math:`\zeta \, G^2 / (2 \rho_m)` with
   :math:`G` the mass flux, is higher, and the charge lower, by the same
   factor.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`A`, :math:`D`
     - cross-section and inner diameter
     - m², m
   * - :math:`A_1`, :math:`A_2`, :math:`B_1`
     - coefficients of the bend angle, of the laminar term and of the
       curvature
     - –
   * - :math:`C_F`
     - correction for the wall friction along the arc
     - –
   * - :math:`f`
     - Swamee-Jain friction factor of a straight pipe
     - –
   * - :math:`G`
     - mass flux
     - kg/(m² s)
   * - :math:`h`, :math:`P`
     - specific enthalpy, pressure
     - J/kg, Pa
   * - :math:`K`
     - absolute roughness of the wall
     - m
   * - :math:`k_{Re}`
     - Reynolds-number factor of the turbulent coefficient, unused (see the
       warning)
     - –
   * - :math:`m_{ch}`
     - charge, mass of fluid in the bend
     - kg
   * - :math:`\dot m`
     - mass flow rate
     - kg/s
   * - :math:`R_0`
     - radius of curvature of the centreline
     - m
   * - :math:`Re`, :math:`Re_{tr}`
     - Reynolds number; at the end of the laminar regime
     - –
   * - :math:`s`, :math:`t`
     - weight of the friction correction, and its argument
     - –
   * - :math:`v`
     - mean velocity
     - m/s
   * - :math:`x`
     - vapour quality
     - –
   * - :math:`\delta`
     - bend angle
     - ° (rad in :math:`R_0 \delta`)
   * - :math:`\zeta`, :math:`\zeta_{loc}`
     - loss coefficient; its part due to the change of direction
     - –
   * - :math:`\mu`, :math:`\rho`, :math:`\rho_m`
     - dynamic viscosity, density, two-phase mixture density
     - Pa s, kg/m³


Assumptions and range of validity
---------------------------------

- The flow is steady and adiabatic.
- The change in height between the inlet and the outlet is neglected.
- The diameter is constant along the bend.
- The properties are those of the inlet. A two-phase mixture is treated as a
  single fluid of density :math:`\rho_m` and of the viscosity of the
  saturated liquid.

The correlations of :footcite:t:`idelchik1986handbook` apply to bends of
circular cross-section. As computed, the correction :math:`C_F` acts only
below :math:`Re_{tr}`, where the Swamee-Jain friction factor that it uses is
outside its range of validity, which is turbulent flow.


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
   * - ``h_su`` or ``T_su``
     - inlet specific enthalpy, or inlet temperature for a single-phase inlet
     - J/kg or K
   * - ``m_dot``
     - mass flow rate
     - kg/s
   * - **Parameters**
     -
     -
   * - ``D``
     - inner diameter, :math:`D`
     - m
   * - ``delta``
     - bend angle, :math:`\delta`
     - °
   * - ``R0``
     - radius of curvature of the centreline, :math:`R_0`
     - m
   * - ``K``
     - absolute roughness, :math:`K` (optional, default 0)
     - m
   * - **Outputs**
     -
     -
   * - ``ex``
     - outlet state
     - SI
   * - ``dP``
     - pressure drop, :math:`\Delta P`
     - Pa
   * - ``charge``
     - mass of fluid in the bend, :math:`m_{ch}`
     - kg
   * - ``velocity``, ``Re``
     - mean velocity and Reynolds number at the inlet
     - m/s, –
   * - ``is_two_phase``, ``rho_l``, ``rho_g``, ``rho_h``
     - whether the inlet is two-phase; densities of the saturated liquid, of
       the saturated vapour and :math:`\rho_m` (``None`` in single phase)
     - –, kg/m³

In the current version, ``print_results`` stops with a ``KeyError``, because
it reads parameters named ``angle`` and ``R0_D`` that the model does not
define.


Example
-------

The following example computes the pressure drop of 0.1 kg/s of water at 3 bar
and 300 K in a 90° bend of 10 mm inner diameter and 20 mm radius of curvature:

.. code-block:: python

   from labothappy.component.pipe.curved_elbow import CurvedElbow

   el = CurvedElbow()
   el.set_inputs(fluid="Water", P_su=3e5, T_su=300.0, m_dot=0.1)
   el.set_parameters(D=0.01, delta=90.0, R0=0.02)
   el.solve()

   el.dP       # 119 Pa
   el.Re       # 14 900
   el.charge   # 0.00246 kg

The pressure drop is 169 Pa for a radius of curvature of 10 mm and 75 Pa for
50 mm. A roughness of 45 μm leaves it unchanged, because the friction
correction is inactive at this Reynolds number. With R410A at 4 bar and a
quality of 0.9, at 0.05 kg/s, the same bend loses 1922 Pa.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.pipe.curved_elbow.CurvedElbow
