Centrifugal mean-line model
===========================

``CompressorRadialMeanLine`` predicts the performance of a centrifugal
compressor stage from its geometry. The stage consists of an impeller, the
rotating wheel whose blades throw the fluid outwards and give it work, a
vaneless space, an annular gap in which the fluid slows down between two plain
walls, and a vaned diffuser, a ring of fixed vanes that slows the fluid further
and converts its kinetic energy into pressure. The model is a mean-line model.
It represents the flow in each blade row by the flow at one representative
radius, the mean radius, and describes it there by velocity triangles. A
velocity triangle is the vector relation between the absolute velocity of the
fluid, the blade speed and the velocity of the fluid seen from the rotating
blade. The triangles give the work transferred to the fluid through Euler's
equation for turbomachines, and empirical correlations give the losses, which
reduce the pressure rise that this work produces. From the inlet state, the
mass flow rate and the rotational speed, the model computes the outlet
pressure, the outlet temperature and the power absorbed. Its loss correlations
are the set that :footcite:t:`meroni2018centrifugal` assembled for the design
of centrifugal compressors in heat pumps.


Equations
---------

The model follows the fluid through five stations: the impeller inlet (1), the
impeller outlet (2), the outlet of the vaneless space (3), the inlet of the
vaned diffuser just inside its vanes (4) and the outlet of the vaned diffuser
(5). At each station it distinguishes the static state of the moving fluid from
its total state, the state that the fluid would reach if it were brought to
rest without loss. The two are linked by

.. math::

   h_0 = h + \frac{v^2}{2}

where :math:`h_0` is the total specific enthalpy, :math:`h` the static
specific enthalpy and :math:`v` the absolute velocity of the fluid. The inlet
pressure and temperature given by the user define the total state at
station 1. Velocities are split into a meridional component :math:`v_m`, in
the plane that contains the axis of rotation (axial at the impeller inlet,
radial at its outlet), and a tangential component :math:`v_u`, in the direction
of rotation.
Flow and blade angles are measured from the meridional direction. CoolProp
computes the fluid properties with its HEOS backend
:footcite:p:`bell2014coolprop`.

Impeller inlet
~~~~~~~~~~~~~~

The blades occupy part of the inlet annulus. The code accounts for them by a
blockage factor, and computes the flow area and the blade speed at the mean
inlet radius:

.. math::

   B_1 = 1 - \frac{Z \, t_b}{2\pi r_1 \sin\chi_1}

   A_{1,th} = \pi \left(r_{1s}^2 - r_{1h}^2\right) B_1

   u_1 = \omega \, r_1, \qquad \omega = \frac{2\pi N_{rot}}{60}

where :math:`B_1` is the blockage factor, :math:`Z` the number of impeller
blades, :math:`t_b` their thickness, :math:`r_1` the mean inlet radius,
:math:`\chi_1` the blade angle at the inlet, :math:`A_{1,th}` the inlet flow
area, :math:`r_{1h}` and :math:`r_{1s}` the hub and shroud radii at the inlet,
:math:`u_1` the blade speed at :math:`r_1`, :math:`\omega` the angular speed
and :math:`N_{rot}` the rotational speed in rpm.

The fluid may enter with a swirl, the prewhirl, whose angle :math:`\alpha_1`
the user sets. The static state at the inlet has the entropy of the total state
and an enthalpy reduced by the kinetic energy, whose meridional part follows
from continuity:

.. math::

   v_{m1} = \frac{\dot m}{\rho_1 A_{1,th}}

   v_{u1} = v_{m1} \tan\alpha_1

   h_1 = h_{01} - \frac{v_{m1}^2 + v_{u1}^2}{2}, \qquad s_1 = s_{01}

where :math:`\dot m` is the mass flow rate, :math:`\rho_1` the static density
at the inlet, :math:`h_{01}` and :math:`s_{01}` the total enthalpy and entropy
at the inlet, and :math:`h_1` and :math:`s_1` the static ones. Because
:math:`\rho_1` depends on :math:`h_1`, the code solves these equations for
:math:`h_1` with Brent's method, between :math:`0.98 \, h_{01}` and
:math:`h_{01}`. The velocity relative to the blades, at the mean radius and at
the hub and shroud, is then

.. math::

   w_1 = \sqrt{v_{m1}^2 + \left(v_{u1} - u_1\right)^2},
   \qquad \beta_1 = \arccos\frac{v_{m1}}{w_1}

   w_{1h} = \sqrt{v_{m1}^2 + u_{1h}^2},
   \qquad \beta_{1h} = \arctan\frac{u_{1h}}{v_{m1}}

   w_{1s} = \sqrt{v_{m1}^2 + u_{1s}^2},
   \qquad \beta_{1s} = \arctan\frac{u_{1s}}{v_{m1}}

where :math:`w` is the relative velocity, :math:`\beta` the relative flow
angle, and :math:`u_{1h}` and :math:`u_{1s}` the blade speeds at the hub and
shroud radii. At the hub and the shroud, the code leaves out the prewhirl.

Impeller outlet
~~~~~~~~~~~~~~~

The blades guide the fluid imperfectly, so that the fluid leaves the impeller
with less swirl than the blade angle implies. The slip factor :math:`\sigma`
expresses this lag; the code takes it from the correlation of
:footcite:t:`wiesner1967slip`. The tangential velocity and the flow area at the
impeller outlet are

.. math::

   \sigma = 1 - \frac{\sqrt{\cos\chi_2}}{Z^{0.7}}

   v_{u2} = \sigma \, u_2 - v_{m2} \tan\chi_2

   A_2 = \left(2\pi r_2 b_2 - Z \, b_2 \, t_b\right)\cos\chi_2

where :math:`\chi_2` is the blade angle at the outlet, measured from the radial
direction (the backsweep), :math:`u_2 = \omega r_2` the blade speed at the
outlet radius :math:`r_2`, :math:`b_2` the blade height at the outlet and
:math:`A_2` the outlet flow area. The code also computes a limiting radius
ratio, beyond which the slip factor should be reduced; see the warning below.

Euler's equation gives the specific work transferred to the fluid, which is
the change of the product of the blade speed and the tangential velocity
between the inlet and the outlet of the impeller:

.. math::

   \Delta h_0 = u_2 \, v_{u2} - u_1 \, v_{u1}

   h_{02} = h_{01} + \Delta h_0

where :math:`\Delta h_0` is the specific work and :math:`h_{02}` the total
enthalpy at the impeller outlet.

The meridional velocity :math:`v_{m2}` at the outlet is the unknown of the
impeller. For a given :math:`v_{m2}`, continuity gives the density
:math:`\rho_2 = \dot m / (v_{m2} A_2)`, the velocity triangle gives the static
enthalpy :math:`h_2 = h_{02} - (v_{m2}^2 + v_{u2}^2)/2`, and these two
properties fix the static state, its entropy :math:`s_2`, and the total
pressure :math:`P_{02} = P(h_{02}, s_2)`. The losses close the problem. The
total enthalpy at the outlet must equal the enthalpy reached by an isentropic
compression to :math:`P_{02}` plus the sum of the impeller losses:

.. math::

   h_{02} = h\left(P_{02}, s_{01}\right) + \sum_k \Delta h_{R,k}

where :math:`\Delta h_{R,k}` are the impeller losses listed below, each
expressed as a specific enthalpy. The code solves this equation for
:math:`v_{m2}` with Brent's method, between the values that give
:math:`\rho_2 = 3 \rho_1` and :math:`\rho_2 = \rho_1`, and stops with an error
when the losses exceed the Euler work. In this formulation every loss reduces
the pressure reached, including the losses that occur outside the blade
passage, such as disc friction, and the power absorbed equals the Euler work.

Impeller losses
~~~~~~~~~~~~~~~

The incidence loss arises when the relative flow meets the blades at an angle
different from the optimum angle :footcite:p:`galvas1973offdesign`:

.. math::

   \Delta h_{inc} = \frac{1}{2} \left[ w_1 \sin\left(|\beta_1| - |\beta_{1,opt}|\right) \right]^2

   \beta_{1,opt} = \arctan\left(\frac{A_1}{A_{1,th}} \tan\chi_1\right),
   \qquad A_1 = 2\pi r_1 b_1

where :math:`b_1` is the blade height at the inlet.

The skin friction loss is the friction of the fluid on the walls of the blade
passage
:footcite:p:`jansen1967impeller,galvas1973offdesign,aungier1995centrifugal`:

.. math::

   \Delta h_{sf} = 2 \, C_f \, \frac{L_b}{D_{hb}} \, \bar w^2,
   \qquad \bar w = \frac{2 w_2 + w_{1s} + w_{1h}}{4}

   L_b = \frac{\pi}{8} \left(2 r_2 - r_{1s} - r_{1h} - b_2 + 2 L_z\right)
         \frac{4}{\cos\beta_{1s} + \cos\beta_{1h} + 2\cos\beta_2}

   D_{hb} = \frac{2 r_2}{\dfrac{Z}{\pi\cos\chi_2} + \dfrac{2 r_2}{b_2}}
          + \frac{2 r_{1s}}{\dfrac{2}{1 - r_{1h}/r_{1s}}
            + \dfrac{2 Z}{\pi\left(1 + r_{1h}/r_{1s}\right)}
              \sqrt{1 + \tan^2\beta_{1s}\left(1 + \dfrac{(r_{1h}/r_{1s})^2}{2}\right)}}

where :math:`C_f = 0.004` is the skin friction coefficient, :math:`L_b` the
length of the blade passage, :math:`D_{hb}` its hydraulic diameter,
:math:`L_z` the axial length of the impeller, :math:`w_2` the relative
velocity at the outlet and :math:`\beta_2` the relative flow angle there.

The blade loading loss comes from the boundary layers that grow on the blades
as the relative flow decelerates :footcite:p:`coppage1956supersonic`. A
diffusion factor :math:`D_f` measures this deceleration:

.. math::

   D_f = 1 - \frac{w_2}{w_{1s}}
         + \frac{0.75 \, \Delta h_0 / u_2^2}
           {\dfrac{w_{1s}}{w_2}\left[\dfrac{Z}{\pi}\left(1 - \dfrac{r_{1s}}{r_2}\right) + 2\dfrac{r_{1s}}{r_2}\right]}

   \Delta h_{bl} = 0.05 \, D_f^2 \, u_2^2

The clearance loss is due to the fluid that leaks over the blade tips, through
the gap between the blades and the casing :footcite:p:`jansen1967impeller`:

.. math::

   \Delta h_{cl} = 0.6 \, \frac{\varepsilon}{b_2} \, |v_{u2}|
     \sqrt{\frac{4\pi}{b_2 Z}
           \frac{r_{1s}^2 - r_{1h}^2}{\left(r_2 - r_{1s}\right)\left(1 + \rho_2/\rho_1\right)}
           \, |v_{u2}| \, v_{m1}}

where :math:`\varepsilon` is the tip clearance.

The mixing loss is the loss of the sudden expansion that follows the impeller,
where the wake of low-velocity fluid behind the blades mixes with the main flow
:footcite:p:`jansen1967impeller,japikse1996centrifugal`:

.. math::

   \Delta h_{mix} = \frac{1}{2} \, \frac{v_2^2}{1 + \tan^2\alpha_2}
                    \left(\frac{1 - \varepsilon_w - b^*}{1 - \varepsilon_w}\right)^2

where :math:`\alpha_2 = \arccos(v_{m2}/v_2)` is the absolute flow angle at the
outlet, :math:`\varepsilon_w = 0.366` the wake fraction, the root of
:math:`0.93 \, \varepsilon_w^2 + 0.07 \, \varepsilon_w = 0.15`, and
:math:`b^* = 1` the ratio of the diffuser width to the impeller outlet width.
With these constants the loss reduces to :math:`0.166 \, v_{m2}^2`.

The disc friction loss is the work dissipated by the friction of the fluid on
the back face of the impeller disc :footcite:p:`jansen1967impeller`:

.. math::

   \Delta h_{df} = \frac{K_f \, \bar\rho \, u_2^3 \, r_2^2}{4 \, \dot m},
   \qquad \bar\rho = \frac{\rho_1 + \rho_2}{2}

   K_f = \frac{3.7 \left(\varepsilon_b / b_2\right)^{0.1}}{Re_2^{0.5}}
   \quad \text{if } Re_2 < 3 \times 10^5,
   \qquad
   K_f = \frac{0.102 \left(\varepsilon_b / b_2\right)^{0.1}}{Re_2^{0.2}}
   \quad \text{otherwise}

   Re_2 = \frac{\rho_2 \, u_2 \, r_2}{\mu_2}

where :math:`\varepsilon_b` is the gap between the back face of the disc and
the casing, :math:`Re_2` the Reynolds number of the disc and :math:`\mu_2` the
dynamic viscosity at the outlet.

The recirculation loss is the work spent on fluid that flows back into the
impeller near its outlet :footcite:p:`oh1997lossmodels`:

.. math::

   \Delta h_{rc} = 8 \times 10^{-5} \, \sinh\left(3.5 \, \alpha_2^3\right) D_f^2 \, u_2^2

where :math:`\alpha_2` is in radians. The sum of these seven terms is the
total impeller loss :math:`\sum_k \Delta h_{R,k}`.

Vaneless space
~~~~~~~~~~~~~~

In the vaneless space, the code imposes the rise of static pressure through a
pressure recovery coefficient, keeps the total enthalpy and the flow angle,
and seeks the entropy at its outlet:

.. math::

   P_3 = P_2 + C_p \left(P_{02} - P_2\right)

   h_{03} = h_{02}, \qquad \alpha_3 = \alpha_2

   \min_{s_3} \left[\dot m - \frac{\rho_3 \, v_3 \cos\alpha_3 \, A_2}
                                {\sqrt{1 - C_p - K}}\right]^2,
   \qquad K = \frac{P_{02} - P_{03}}{P_{02} - P_2}

where :math:`C_p` is the pressure recovery coefficient, :math:`K` the total
pressure loss coefficient of the vaneless space,
:math:`v_3 = \sqrt{2 (h_{03} - h_3)}`, and the static state 3 follows from
:math:`P_3` and :math:`s_3`. The minimisation, by the L-BFGS-B method, keeps
:math:`s_3` between :math:`s_2` and the entropy of the state
:math:`(h_{03}, P_3)`.

Vaned diffuser
~~~~~~~~~~~~~~

At the inlet of the vaned diffuser (station 4), the code keeps the entropy,
the total enthalpy and the tangential velocity of station 3, and finds the
static enthalpy :math:`h_4` that satisfies continuity through the full annulus,
with Brent's method:

.. math::

   v_{m4} = \sqrt{2 \left(h_{04} - h_4\right) - v_{u4}^2}
          = \frac{\dot m}{\rho_4 \, 2\pi r_3 b_3}

   \alpha_4 = \arctan\frac{v_{u4}}{v_{m4}}

where :math:`r_3` and :math:`b_3` are the inlet radius and height of the
diffuser vanes. The throat of the diffuser, the narrowest section between two
vanes, then has the area

.. math::

   A_{3,th} = Z \, b_3 \left(\frac{2\pi r_3}{Z} \cos\alpha_4 - t_b\right)

because the code gives the diffuser as many vanes as the impeller has blades,
with the same thickness. The outlet area of the diffuser scales with the radius
and the height of the vanes:

.. math::

   A_5 = A_{3,th} \, \frac{b_5}{b_3} \, \frac{r_5}{r_3}

At the diffuser outlet the fluid leaves at the vane angle,
:math:`\alpha_5 = \chi_5`. The outlet velocity :math:`v_5` and the static
pressure :math:`P_5` satisfy the energy balance, with the diffuser losses, and
continuity:

.. math::

   h_{05} - \frac{v_5^2}{2} = h\left(P_5, s_4\right) + \Delta h_{inc,S} + \Delta h_{f,S}

   \rho\left(h_5, P_5\right) \, v_5 \cos\alpha_5 \, A_5 = \dot m

where :math:`h_{05} = h_{02}`, because no work is exchanged after the impeller.
The code solves this pair with a bounded least-squares method (trust region
reflective), with :math:`v_5` between 1 m/s and :math:`\dot m / (\rho_4 A_5)`,
and :math:`P_5` between 1.01 and 1.5 times the inlet pressure.

The diffuser losses are an incidence loss and a friction loss
:footcite:p:`conrad1980vaneisland`:

.. math::

   \Delta h_{inc,S} = 0.6 \, \frac{w_4^2}{2} \, \sin^2\left(\beta_{4,opt} - \beta_4\right),
   \qquad \beta_{4,opt} = \arctan\left(\frac{A_3}{A_{3,th}} \tan\chi_4\right)

   \Delta h_{f,S} = 2 \, C_f \, v_{m5}^2 \, \frac{r_5 - r_3}{\cos\left[(\alpha_3 + \chi_5)/2\right]}

where :math:`A_3 = 2\pi r_3 b_3`, :math:`\chi_4` and :math:`\chi_5` are the
vane angles at the inlet and the outlet, :math:`C_f = 0.004`, and
:math:`w_4` and :math:`\beta_4` are the velocity and flow angle at station 4
relative to a frame that moves at the speed :math:`u_2 r_3 / r_2`.

Performance
~~~~~~~~~~~

The power absorbed and the two isentropic efficiencies are

.. math::

   \dot W = \dot m \left(h_{05} - h_{01}\right) = \dot m \, \Delta h_0

   \eta_{is} = \frac{h\left(P_5, s_{01}\right) - h_{01}}{h_5 - h_{01}}

   \eta_{is,tt} = \frac{h\left(P_{05}, s_{01}\right) - h_{01}}{h_{05} - h_{01}}

where :math:`\eta_{is}` relates the outlet static pressure to the outlet
static enthalpy, and :math:`\eta_{is,tt}`, the total-to-total efficiency,
relates the outlet total pressure to the work. The outlet connector receives
the total state at station 5. The code also reports four indicators that a
designer checks against limits: the relative Mach numbers
:math:`w_1/a_1` and :math:`w_{1s}/a_1` at the inlet, where :math:`a_1` is the
speed of sound, the deceleration ratio :math:`w_2/w_{1s}` of the relative flow
in the impeller, and the degree of reaction
:math:`1 - (v_{u1} + v_{u2})/(2 u_2)`, the share of the static pressure rise
that occurs in the impeller.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`A_1`, :math:`A_{1,th}`
     - inlet area at the mean radius, inlet flow area
     - m²
   * - :math:`A_2`, :math:`A_3`, :math:`A_{3,th}`, :math:`A_5`
     - impeller outlet flow area, diffuser inlet area, diffuser throat area,
       diffuser outlet area
     - m²
   * - :math:`B_1`
     - blockage factor at the impeller inlet
     - –
   * - :math:`b_1`, :math:`b_2`, :math:`b_3`, :math:`b_5`
     - blade or vane heights at stations 1, 2, 3 and 5
     - m
   * - :math:`C_f`
     - skin friction coefficient (0.004)
     - –
   * - :math:`C_p`, :math:`K`
     - pressure recovery and total pressure loss coefficients of the vaneless
       space
     - –
   * - :math:`D_f`
     - diffusion factor of the impeller
     - –
   * - :math:`h`, :math:`h_0`, :math:`s`, :math:`P`, :math:`P_0`, :math:`\rho`
     - static and total specific enthalpy, specific entropy, static and total
       pressure, density
     - SI
   * - :math:`L_z`
     - axial length of the impeller
     - m
   * - :math:`\dot m`
     - mass flow rate
     - kg/s
   * - :math:`N_{rot}`, :math:`\omega`
     - rotational speed, angular speed
     - rpm, rad/s
   * - :math:`r_1`, :math:`r_{1h}`, :math:`r_{1s}`
     - mean, hub and shroud radii at the impeller inlet
     - m
   * - :math:`r_2`, :math:`r_3`, :math:`r_5`
     - impeller outlet radius, diffuser inlet and outlet radii
     - m
   * - :math:`t_b`
     - blade thickness
     - m
   * - :math:`u`
     - blade speed
     - m/s
   * - :math:`v`, :math:`v_m`, :math:`v_u`, :math:`w`
     - absolute velocity, its meridional and tangential components, relative
       velocity
     - m/s
   * - :math:`\dot W`, :math:`\Delta h_0`
     - power absorbed, specific work
     - W, J/kg
   * - :math:`Z`
     - number of impeller blades (and of diffuser vanes)
     - –
   * - :math:`\alpha`, :math:`\beta`
     - absolute and relative flow angles, from the meridional direction
     - rad
   * - :math:`\chi_1`, :math:`\chi_2`, :math:`\chi_4`, :math:`\chi_5`
     - blade or vane angles at stations 1, 2, 4 and 5
     - °
   * - :math:`\Delta h_{R,k}`, :math:`\Delta h_{inc,S}`, :math:`\Delta h_{f,S}`
     - impeller losses, diffuser incidence and friction losses
     - J/kg
   * - :math:`\varepsilon`, :math:`\varepsilon_b`
     - tip clearance, back-face clearance
     - m
   * - :math:`\eta_{is}`, :math:`\eta_{is,tt}`
     - isentropic efficiencies defined above
     - –
   * - :math:`\sigma`
     - slip factor
     - –


Assumptions and range of validity
---------------------------------

- The compressor operates in steady state and exchanges no heat with the
  ambient.
- The flow at the mean radius of each station represents the whole flow.
- The inlet pressure and temperature form the total state at the impeller
  inlet.
- The losses reduce the pressure rise; the power absorbed equals the Euler
  work, with no separate allowance for disc friction or recirculation.
- The skin friction coefficient is fixed at 0.004. The code computes a
  friction factor from the surface roughness ``k_imp`` but does not use it, so
  ``k_imp`` has no effect on the results.
- The vaned diffuser has as many vanes as the impeller has blades, with the
  same thickness.
- The model checks neither choke nor surge, and it does not treat two-phase
  flow.

The model applies to single-stage centrifugal compressors with a vaned
diffuser and to any fluid known to CoolProp. Because its loss correlations are
empirical, its predictions for a new geometry remain estimates until they are
compared with measurements.

.. warning::

   The current version has the following defects, found on the example of the
   library (below).

   - The diffuser outlet equations are not solved. The upper bound on
     :math:`v_5` assumes that the density rises through the diffuser, whereas
     the solution of the example lies above it (:math:`v_5` = 72.7 m/s,
     :math:`P_5` = 87.0 bar). The solver stops at the bound,
     :math:`v_5` = 70.1 m/s, where the energy balance misses by 1.31 kJ/kg,
     and reports :math:`P_5` = 94.4 bar.
   - In the vaneless space the minimisation stops at its lower bound,
     :math:`s_3 = s_2`, where the mass balance gives 2.21 kg/s instead of
     2.15 kg/s.
   - The diffuser incidence loss uses a velocity relative to a moving frame,
     although the vanes are fixed, and the tangent of :math:`\chi_4` is taken
     of a value in degrees as if it were in radians. In the friction loss,
     :math:`\chi_5` (degrees) is added to :math:`\alpha_3` (radians), and the
     length :math:`r_5 - r_3` is not divided by a hydraulic diameter, so that
     the term is not homogeneous to a specific enthalpy.
   - When :math:`r_1/r_2` exceeds the limiting ratio of the slip factor, the
     code reads ``xhi2`` from the inputs instead of the parameters and stops
     with a ``KeyError``.
   - Near the critical point, the static state at the inlet can fall inside the
     two-phase region (quality 0.51 in the example). CoolProp then gives no
     speed of sound, the code stores -1 instead, and the inlet Mach numbers
     come out negative.
   - The inlet connector computes ``su.h`` with a tabulated CoolProp backend,
     which near the critical point differs from the HEOS value that the model
     uses (328.1 against 336.9 kJ/kg in the example). Take the power from
     ``W.W_dot``, not from ``ex.h - su.h``.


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
     - total pressure and total temperature at the inlet
     - Pa, K
   * - ``m_dot``
     - mass flow rate
     - kg/s
   * - ``N_rot``
     - rotational speed
     - rpm
   * - **Parameters**
     -
     -
   * - ``r1``, ``r1h``, ``r1s``
     - mean, hub and shroud radii at the impeller inlet, :math:`r_1`,
       :math:`r_{1h}`, :math:`r_{1s}`
     - m
   * - ``b1``
     - blade height at the impeller inlet, :math:`b_1`
     - m
   * - ``alpha1_des``
     - prewhirl angle, :math:`\alpha_1`
     - °
   * - ``xhi1``, ``xhi2``
     - blade angles at the impeller inlet and outlet, :math:`\chi_1`,
       :math:`\chi_2`
     - °
   * - ``n_blade_R``
     - number of impeller blades (and diffuser vanes), :math:`Z`
     - –
   * - ``t_b``
     - blade thickness, :math:`t_b`
     - m
   * - ``L_z``
     - axial length of the impeller, :math:`L_z`
     - m
   * - ``r2``, ``b2``
     - impeller outlet radius and blade height, :math:`r_2`, :math:`b_2`
     - m
   * - ``eps_imp``
     - tip clearance, :math:`\varepsilon`
     - m
   * - ``eps_bf_imp``
     - back-face clearance, :math:`\varepsilon_b`
     - m
   * - ``k_imp``
     - surface roughness (no effect, see the assumptions)
     - m
   * - ``CP``
     - pressure recovery coefficient of the vaneless space, :math:`C_p`
     - –
   * - ``r3``, ``b3``
     - diffuser inlet radius and vane height, :math:`r_3`, :math:`b_3`
     - m
   * - ``r5``, ``b5``
     - diffuser outlet radius and vane height, :math:`r_5`, :math:`b_5`
     - m
   * - ``xhi4``, ``xhi5``
     - vane angles at the diffuser inlet and outlet, :math:`\chi_4`,
       :math:`\chi_5`
     - °
   * - **Outputs**
     -
     -
   * - ``ex``
     - total state at the diffuser outlet (``ex.p`` is :math:`P_{05}`,
       ``ex.T`` the total temperature)
     - SI
   * - ``W.W_dot``, ``W.w``
     - power absorbed :math:`\dot W`, specific work :math:`\Delta h_0`
     - W, J/kg
   * - ``eta_is``, ``eta_is_tt``
     - :math:`\eta_{is}`, :math:`\eta_{is,tt}`
     - –
   * - ``static_states``, ``total_states``
     - dictionaries of the states at stations 1 to 5 (keys ``'H'``, ``'S'``,
       ``'P'``, ``'D'``, ``'A'``, ``'V'``)
     - SI
   * - ``Vel_Tri_R``, ``Vel_Tri_S``
     - velocities and angles of the impeller and diffuser triangles
     - m/s, rad
   * - ``rotor_losses``, ``stator_losses``
     - losses by mechanism (``'inc'``, ``'f'``, ``'bl'``, ``'cl'``, ``'ml'``,
       ``'df'``, ``'rc'``, ``'tot'``)
     - J/kg
   * - ``M1_rel``, ``M1s_rel``, ``W2_W1s``, ``DR``
     - inlet relative Mach numbers, deceleration ratio, degree of reaction
     - –

All parameters are required and have no default value. The model does not
check them before solving, so a missing parameter stops it with a
``KeyError``.


Example
-------

The following example is the supercritical CO\ :sub:`2` compressor of the
example script of the library, which compresses 2.15 kg/s from 76.9 bar and
305.97 K at 50 000 rpm:

.. code-block:: python

   import numpy as np
   from labothappy.component.compressor.compressor_radial_mean_line import CompressorRadialMeanLine

   cp = CompressorRadialMeanLine()
   cp.set_inputs(fluid="CO2", P_su=76.9e5, T_su=305.97, m_dot=2.15, N_rot=50000)
   cp.set_parameters(
       r1=0.0077, r1h=0.0042, r1s=0.011, b1=0.00684,
       alpha1_des=1.063*180/np.pi, xhi1=46.89, xhi2=43.44,
       n_blade_R=15, t_b=0.762e-3, L_z=0.1137, r2=0.0217, b2=0.00216,
       eps_imp=0.254e-3, eps_bf_imp=0.254e-3, k_imp=0.01e-3, CP=0.44,
       r3=0.0396, b3=0.00216, r5=0.0494, b5=0.00216,
       xhi4=1.433*180/np.pi, xhi5=0.00036*180/np.pi,
   )
   cp.solve()

   cp.ex.p        # 1.002e7 Pa (total pressure)
   cp.ex.T        # 317.7 K (total temperature)
   cp.W.W_dot     # 15 414 W
   cp.eta_is_tt   # 0.656

These results carry the defects listed in the warning above; in particular,
the diffuser outlet equations are not satisfied at the reported point. The file
``labothappy/component/examples/compressor/compressor_radial_mean_line_example.py``
gives the complete script.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.compressor.compressor_radial_mean_line.CompressorRadialMeanLine
