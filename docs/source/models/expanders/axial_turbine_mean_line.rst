Axial turbine mean-line model
=============================

``AxialTurbineMeanLine`` predicts the performance of a multi-stage axial
turbine from the geometry of its blade rows. Each stage of an axial turbine
consists of a stator, a ring of fixed vanes that accelerates the fluid and
turns it in the direction of rotation, followed by a rotor, a ring of blades
fixed to the shaft that turns the fluid back and extracts work from it. The
model is a mean-line model. It represents the flow in each blade row by the
flow at the mean radius of the machine, and describes it there by velocity
triangles. A velocity triangle is the vector relation between the absolute
velocity of the fluid, the blade speed and the velocity of the fluid seen from
the rotating blades. The triangles give the work extracted through Euler's
equation for turbomachines, and the loss model of
:footcite:t:`aungier2006turbine` gives the losses of each row, which lower the
total pressure at its outlet. From the inlet state, the mass flow rate and the
rotational speed, the model computes, row after row, the outlet pressure, the
power produced and the isentropic efficiency. The implementation follows the
mean-line model that :footcite:t:`salah2023sco2turbines` developed for
supercritical CO\ :sub:`2` turbines. The class can also replace the mean-line
calculation by the interpolation of a performance map that the model itself has
generated.


Equations
---------

The machine has :math:`n` stages followed by an exit row, a last ring of fixed
vanes. In each stage, the code numbers the stator inlet 1, the stator outlet,
which is also the rotor inlet, 2, and the rotor outlet 3. All rows share the
mean radius :math:`r_m`, so that the blade speed is the same in every row:

.. math::

   u = \omega \, r_m, \qquad \omega = \frac{2\pi N_{rot}}{60}

where :math:`u` is the blade speed, :math:`\omega` the angular speed and
:math:`N_{rot}` the rotational speed in rpm. Velocities are split into an axial
component :math:`v_m` and a tangential component :math:`v_u`, positive in the
direction of rotation. The flow angles :math:`\alpha` (absolute) and
:math:`\beta` (relative to the rotor) and the blade angles :math:`\chi` are
measured from the axial direction, and the velocity triangles link them
through

.. math::

   v_u = v_m \tan\alpha

   w_u = v_u - u = v_m \tan\beta

where :math:`w_u` is the tangential component of the velocity :math:`w`
relative to the rotor. At each station the code distinguishes the static state
of the moving fluid from its total state, the state that the fluid would reach
if it were brought to rest without loss, with :math:`h_0 = h + v^2/2`. CoolProp
computes the fluid properties with its HEOS backend
:footcite:p:`bell2014coolprop`.

Stator row
~~~~~~~~~~

The unknowns of a stator row are the static enthalpy :math:`h_2` and the
static pressure :math:`P_2` at its outlet. For given values, continuity at the
outlet gives the axial velocity, which the code also uses at the inlet of the
row:

.. math::

   v_m = \frac{\dot m}{\rho_2 \, 2\pi r_m b_S}

where :math:`\dot m` is the mass flow rate, :math:`\rho_2` the static density
at the outlet and :math:`b_S` the blade height of the stator. In the first
stage, the fluid enters at the inlet blade angle, :math:`\alpha_1 = \chi_{S1}`.
In the following stages it comes from the previous rotor, so that
:math:`v_{u1} = v_m \tan\beta_3 + u`, where :math:`\beta_3` is the outlet flow
angle of that rotor. The static state at the inlet is known, from the inputs
``P_su`` and ``T_su`` in the first stage and from the outlet of the previous
rotor in the others. The total enthalpy at the inlet is then

.. math::

   h_{01} = h_1 + \frac{v_m^2 + v_{u1}^2}{2}

The fluid leaves the vanes at the outlet blade angle plus a deviation
:math:`\delta_S`, defined below, and keeps its total enthalpy, because a fixed
row exchanges no work:

.. math::

   \alpha_2 = \chi_{S2} + \delta_S

   v_2 = \frac{v_m}{\cos\alpha_2}

   h_2 = h_{01} - \frac{v_2^2}{2}

The losses lower the total pressure. The loss coefficient :math:`Y` of
Aungier relates the loss of total pressure to the dynamic pressure at the
outlet of the row:

.. math::

   Y = \frac{P_{01} - P_{02}}{P_{02} - P_2}

   P_{02} = \frac{P_{01} + Y P_2}{1 + Y}

where :math:`P_{01}` and :math:`P_{02}` are the total pressures at the inlet
and the outlet. The total state :math:`(h_{01}, P_{02})` gives the outlet
entropy :math:`s_2`, and the static state :math:`(h_2, s_2)` gives a new value
of :math:`P_2`. The code iterates on :math:`h_2` and :math:`P_2` with
Wegstein's method, a fixed-point iteration accelerated by a secant estimate of
its slope, until their relative change falls below :math:`10^{-6}`, within at
most 100 iterations. The parameter ``damping`` relaxes the first step.

Rotor row
~~~~~~~~~

The rotor row follows the same steps in the frame of the rotating blades. Its
unknowns are the static enthalpy :math:`h_3` and pressure :math:`P_3` at its
outlet:

.. math::

   v_m = \frac{\dot m}{\rho_3 \, 2\pi r_m b_R}

   v_{u2} = v_m \tan\alpha_2

   w_2 = \sqrt{v_m^2 + \left(v_{u2} - u\right)^2},
   \qquad \beta_2 = \arctan\frac{v_{u2} - u}{v_m}

   h_{02,r} = h_2 + \frac{w_2^2}{2}

   \beta_3 = \chi_{R2} + \delta_R

   w_3 = \frac{v_m}{\cos\beta_3}

   h_3 = h_{02,r} - \frac{w_3^2}{2}

   P_{03,r} = \frac{P_{02,r} + Y_R P_3}{1 + Y_R}

where :math:`b_R` is the blade height of the rotor, :math:`\chi_{R2}` its
outlet blade angle, :math:`\delta_R` its deviation, :math:`Y_R` its loss
coefficient, and :math:`h_{0,r}` and :math:`P_{0,r}` the total enthalpy and
pressure relative to the rotor, computed with the relative velocity :math:`w`
instead of :math:`v`. As in the stator, the code iterates on :math:`h_3` and
:math:`P_3` with Wegstein's method. Because the blade speed is the same at the
inlet and the outlet of the rotor, the relative total enthalpy is conserved
across it. The drop of absolute total enthalpy across the rotor therefore
equals the Euler work, the specific work extracted from the fluid:

.. math::

   h_{02} - h_{03} = u \left(v_{u2} - v_{u3}\right)

The outlet static state of the rotor is the inlet static state of the next
stator.

Deviation
~~~~~~~~~

The deviation :math:`\delta` is the difference between the flow angle and the
blade angle at the outlet of a row. The code takes it from Aungier, as a
function of the throat opening :math:`o`, the narrowest distance between two
neighbouring blades, and of the pitch :math:`s`, the distance between two
blades along the circumference:

.. math::

   \beta_g = \arcsin\frac{o}{s}

   \delta_0 = \arcsin\left[\frac{o}{s}\left(1 + \left(1 - \frac{o}{s}\right)
              \left(\frac{2\beta_g}{\pi}\right)^2\right)\right] - \beta_g

   \delta = \delta_0 \quad \text{if } M \le 0.5,
   \qquad
   \delta = \delta_0 \left(1 - 10 X^3 + 15 X^4 - 6 X^5\right),
   \quad X = 2M - 1, \quad \text{if } M > 0.5

where :math:`\beta_g` is the gauging angle of the row and :math:`M` the outlet
Mach number, the ratio of the outlet velocity (absolute for a stator, relative
for a rotor) to the speed of sound. The correction brings the deviation to zero
at :math:`M = 1`; the code applies it without limit above :math:`M = 1`.

Loss model
~~~~~~~~~~

The loss coefficient of a row is the sum of seven terms,

.. math::

   Y = Y_p + Y_s + Y_{cl} + Y_{te} + Y_{ex} + Y_{sh} + Y_{lw}

the profile, secondary, tip clearance, trailing-edge, supersonic expansion,
shock and lashing-wire losses :footcite:p:`aungier2006turbine`. The
correlations use angles measured from the tangential direction,
:math:`\alpha' = 90^\circ - \alpha`. The code passes the rotor angles with their
sign changed, so that a rotor appears to the correlations as a stator. In what
follows, :math:`\alpha_1'` and :math:`\alpha_2'` are the inlet and outlet flow
angles of the row in its own frame, :math:`\beta_1'` its inlet blade angle,
:math:`c` the chord (the length of the blade profile), :math:`b` the blade
height, :math:`t_{max}` the maximum blade thickness, :math:`M_1` and
:math:`M_2` the inlet and outlet Mach numbers in the frame of the row, and
:math:`\rho_2`, :math:`\mu_2` and :math:`w_2` the density, viscosity and
velocity at the outlet of the row, in its frame.

The profile loss comes from the boundary layers on the blade surfaces. The
correlation interpolates it between nozzle blades, which receive the flow
axially, and impulse blades, whose outlet angle equals their inlet angle:

.. math::

   \xi = \frac{90^\circ - \beta_1'}{90^\circ - \alpha_2'}

   Y_p = K_{mod} K_{inc} K_M K_p K_{Re}
         \left[\left(Y_{p1} + \xi^2 \left(Y_{p2} - Y_{p1}\right)\right)
         \left(\frac{5 \, t_{max}}{c}\right)^{\xi} - \Delta Y_{te}\right]

where :math:`Y_{p1}` and :math:`Y_{p2}` are the losses of nozzle and impulse
blades, polynomial fits in :math:`s/c` and :math:`\alpha_2'` that are not
reproduced here, :math:`K_{mod} = 0.67` is the factor of
:footcite:t:`kacker1982meanline` for modern blading, and
:math:`\Delta Y_{te}` is the trailing-edge loss of a blade of thickness
:math:`0.02 \, s`, which the code subtracts because :math:`Y_{te}` counts the
trailing-edge loss separately. The code stops with an error when
:math:`|\xi| > 1.3`. The four correction factors account for
incidence, outlet Mach number, compressibility and Reynolds number:

- :math:`K_{inc}` is a piecewise function of :math:`i/i_s`, where the incidence
  :math:`i = \beta_1' - \alpha_1'` is the angle between the blade and the flow
  at the inlet, and the stalling incidence :math:`i_s` is a polynomial fit in
  :math:`\xi`, :math:`\alpha_2'` and :math:`s/c`. :math:`K_{inc}` is capped
  at 20.
- :math:`K_M = 1 + \left[1.65 (M_2 - 0.6) + 240 (M_2 - 0.06)^2\right]
  (s/R_c)^{3 M_2 - 0.6}` for :math:`0.6 < M_2 \le 1`, and 1 otherwise, where
  :math:`R_c` is the radius of curvature of the suction surface.
- :math:`K_p = 1 - (1 - K_1) X^2`, with
  :math:`K_1 = 1 - 1.25 \max(\hat M_2 - 0.2, 0)`,
  :math:`X = \hat M_1 / \max(\hat M_1, \hat M_2)`,
  :math:`\hat M_1 = \min(M_1, 0.566)` and :math:`\hat M_2 = \min(M_2, 1)`.
- :math:`K_{Re}` depends on :math:`Re_c = \rho_2 w_2 c / \mu_2` and on the
  roughness Reynolds number :math:`Re_r = 100 \, c / e`, where :math:`e` is
  the blade roughness. It equals :math:`\sqrt{10^5 / Re_c}` below
  :math:`Re_c = 10^5`, 1 up to :math:`5 \times 10^5`, and above that
  :math:`\left[\log_{10}(5 \times 10^5) / \log_{10} Re\right]^{2.58}`, with
  :math:`Re = Re_r` when :math:`Re_c > Re_r` and :math:`Re = Re_c` otherwise.

The secondary loss comes from the vortices that the turning of the flow
creates near the hub and the casing. It depends on the loading of the blades,
measured by the lift coefficient :math:`C_L` and the loading parameter
:math:`Z` of Ainley:

.. math::

   C_L = 2 \left(\cot\alpha_1' + \cot\alpha_2'\right) \frac{s}{c}

   Z = \left(\frac{C_L \, c}{s}\right)^2 \frac{\sin^2\alpha_2'}{\sin^3\alpha_m'}

   \hat Y_s = 0.0334 \, F_{AR} \, Z \, \frac{\sin\alpha_2'}{\sin\beta_1'}

   Y_s = K_s K_{Re} \sqrt{\frac{\hat Y_s^2}{1 + 7.5 \, \hat Y_s^2}}

where :math:`F_{AR} = c/b` if :math:`b/c \ge 2` and
:math:`0.5 \, (2c/b)^{0.7}` otherwise accounts for the aspect ratio of the
blade, and
:math:`K_s = 1 - (1 - K_p)(b_z/b)^2 / \left[1 + (b_z/b)^2\right]`, with
:math:`b_z = c \sin\beta_1'`, corrects for compressibility. For this term the
code takes the mean flow angle as
:math:`\alpha_m' = \arctan\left[(\cot\alpha_1' + \cot\alpha_2')/2\right]`.

The tip clearance loss comes from the fluid that leaks over the tips of the
rotor blades, through the gap :math:`\delta_{tip}` between the blades and the
casing (zero for stators):

.. math::

   Y_{cl} = 0.47 \, Z \, \frac{c}{b} \left(\frac{\delta_{tip}}{c}\right)^{0.78}

where, for this term, the code computes :math:`Z` with the mean flow angle
:math:`\alpha_m' = 90^\circ - \arctan\left[(\cot\alpha_1' + \cot\alpha_2')/2\right]`.

The trailing-edge loss comes from the wake behind the thickness
:math:`t_{TE}` of the trailing edge, the supersonic expansion loss from the
expansion of the flow beyond the throat when the outlet is supersonic, and the
shock loss from the shock waves that form near the leading edge at high inlet
Mach numbers:

.. math::

   Y_{te} = \left(\frac{s \sin\beta_g}{s \sin\beta_g - t_{TE}} - 1\right)^2

   Y_{ex} = \left(\frac{M_2 - 1}{M_2}\right)^2 \quad \text{if } M_2 > 1,
   \qquad Y_{ex} = 0 \quad \text{otherwise}

   Y_{sh} = \sqrt{\frac{\hat Y_{sh}^2}{1 + \hat Y_{sh}^2}},
   \qquad \hat Y_{sh} = 0.8 \, X_1^2 + X_2^2

where :math:`X_1 = \max(M_1 - 0.4, 0)` and
:math:`X_2 = \max(M_1/M_2 - 1, 0)`. Finally, lashing wires, wires that link
the blades of a long row to damp their vibrations, cause a drag loss:

.. math::

   Y_{lw} = \frac{N_{lw} \, C_D \, D_{lw} \, v_m^2}{b \, w_2^2}

where :math:`N_{lw}` is the number of wires, :math:`D_{lw}` their diameter,
and :math:`C_D` their drag coefficient, 1 when
:math:`\rho_2 v_m D_{lw} / \mu_2 \le 5 \times 10^5` and 0.35 above.

Exit row
~~~~~~~~

The exit row, the stator after the last stage, uses a different loss model, of
the kind used for compressor cascades, based on an equivalent diffusion ratio.
The code computes an equivalent diffusion
ratio :math:`D_e`, a profile loss and an end-wall loss, and subtracts the
total pressure loss from the inlet total pressure:

.. math::

   D_e = \frac{\cos\alpha_2}{\cos\alpha_1}
         \left[1.12 + 0.0117 \left(\alpha_1 - \chi_{S1}\right)
         + 0.61 \, \frac{\cos^2\alpha_1}{\sigma_S}
           \left(\tan\alpha_1 - \tan\alpha_2\right)\right]

   Y_p = \frac{0.004 \left[1 + 3.1 (D_e - 1)^2 + 0.4 (D_e - 1)^8\right]}
              {\sigma_S \cos\alpha_2 \, (v_1/v_2)^2 / 2}

   Y_{ew} = 0.02 \, \frac{\sigma_S}{b/c} \, \frac{\cos^2\alpha_1}{\cos^3\left[(\alpha_1 + \alpha_2)/2\right]}

   P_{02} = P_{01} - \left(Y_p + Y_{ew}\right) \frac{\rho_1 v_1^2}{2}

where :math:`\sigma_S = c/s` is the solidity of the row and the angles are in
radians. The outlet angle follows from the outlet velocity,
:math:`\alpha_2 = \arctan\left(\sqrt{v_2^2 - v_m^2} / v_m\right)` with
:math:`v_2 = \sqrt{2 (h_{01} - h_2)}`. Because this row has no condition on its
outlet angle, the static enthalpy :math:`h_2` at its outlet keeps its initial
value, :math:`h_2 = h_1 - \Delta h_{0,g}/2`, where :math:`\Delta h_{0,g}` is
the difference :math:`h_{01} - h_{03,r}` of the first stage.

Performance
~~~~~~~~~~~

The power produced and the isentropic efficiency are

.. math::

   \dot W = \dot m \left(h_{01} - h_{ex}\right)

   \eta_{is} = \frac{h_{01} - h_{ex}}{h_{01} - h\left(P_{ex}, s_1\right)}

where :math:`h_{01}` is the total enthalpy at the turbine inlet, :math:`s_1`
the inlet entropy, and :math:`h_{ex}` and :math:`P_{ex}` the static enthalpy
and pressure at the outlet of the exit row. :math:`\eta_{is}` is a
total-to-static efficiency, which counts the kinetic energy that leaves the
turbine as a loss. The outlet pressure is a result of the model. The input
``P_ex`` only sets the initial guess of the pressure ratio of each row,
:math:`(P_{su}/P_{ex})^{1/(2n)}`, or :math:`5^{1/(2n)}` when ``P_ex`` is not
given.

Performance map
~~~~~~~~~~~~~~~

For repeated evaluations, the class can interpolate a performance map instead
of solving the mean-line equations, which take about a second per point. The
function ``generate_map_processes`` solves the model in
parallel on a grid of mass flow rates and speeds, and marks as not converged
the points that fail or give :math:`\eta_{is} < 0.3`. The method ``load_map``
builds, from the converged points, interpolants of the power, the efficiency
and the outlet pressure: linear by default, or thin-plate radial basis
functions, or nearest neighbour. With ``solve_type="map"``, ``solve`` takes
the operating point from these interpolants in one of three modes. Mode
``"M_N"`` gives :math:`P_{ex}`, :math:`\dot W` and :math:`\eta_{is}` from
:math:`\dot m` and :math:`N_{rot}`; mode ``"P_N"`` gives :math:`\dot m` from
:math:`N_{rot}` and :math:`P_{su} - P_{ex}`; mode ``"P_M"`` gives
:math:`N_{rot}` from :math:`\dot m` and :math:`P_{ex}`. With linear
interpolation, outside the convex hull of the map points, the interpolants
return the value of the nearest point. The
outlet enthalpy then follows from the interpolated efficiency,
:math:`h_{ex} = h_{su} - \eta_{is} \left(h_{su} - h(P_{ex}, s_{su})\right)`,
and the power from :math:`\dot W = \dot m (h_{su} - h_{ex})`, where
:math:`h_{su}` and :math:`s_{su}` describe the inlet state.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`b`, :math:`b_S`, :math:`b_R`
     - blade height (of a stator, of a rotor)
     - m
   * - :math:`c`, :math:`s`, :math:`o`
     - chord, pitch, throat opening
     - m
   * - :math:`C_L`, :math:`Z`
     - lift coefficient, loading parameter of Ainley
     - –
   * - :math:`D_e`, :math:`\sigma_S`
     - equivalent diffusion ratio and solidity of the exit row
     - –
   * - :math:`D_{lw}`, :math:`N_{lw}`
     - diameter and number of lashing wires
     - m, –
   * - :math:`e`
     - blade roughness
     - m
   * - :math:`h`, :math:`h_0`, :math:`h_{0,r}`
     - static, total and relative total specific enthalpy
     - J/kg
   * - :math:`K_{mod}`, :math:`K_{inc}`, :math:`K_M`, :math:`K_p`, :math:`K_{Re}`, :math:`K_s`
     - correction factors of the profile and secondary losses
     - –
   * - :math:`M`, :math:`M_1`, :math:`M_2`
     - Mach numbers, at the outlet and at the inlet and outlet of a row
     - –
   * - :math:`\dot m`
     - mass flow rate
     - kg/s
   * - :math:`n`
     - number of stages
     - –
   * - :math:`N_{rot}`, :math:`\omega`
     - rotational speed, angular speed
     - rpm, rad/s
   * - :math:`P`, :math:`P_0`, :math:`P_{0,r}`
     - static, total and relative total pressure
     - Pa
   * - :math:`r_m`
     - mean radius
     - m
   * - :math:`R_c`
     - radius of curvature of the suction surface
     - m
   * - :math:`Re_c`, :math:`Re_r`
     - Reynolds number on the chord, roughness Reynolds number
     - –
   * - :math:`s_1`, :math:`\rho`, :math:`\mu`
     - specific entropy, density, dynamic viscosity
     - SI
   * - :math:`t_{max}`, :math:`t_{TE}`
     - maximum and trailing-edge thicknesses of a blade
     - m
   * - :math:`u`
     - blade speed
     - m/s
   * - :math:`v`, :math:`v_m`, :math:`v_u`, :math:`w`, :math:`w_u`
     - absolute velocity, its axial and tangential components, relative
       velocity and its tangential component
     - m/s
   * - :math:`\dot W`
     - power produced
     - W
   * - :math:`Y`, :math:`Y_p`, :math:`Y_s`, :math:`Y_{cl}`, :math:`Y_{te}`, :math:`Y_{ex}`, :math:`Y_{sh}`, :math:`Y_{lw}`, :math:`Y_{ew}`
     - total pressure loss coefficient and its terms
     - –
   * - :math:`\alpha`, :math:`\beta`, :math:`\chi`
     - absolute flow angle, relative flow angle, blade angle, from the axial
       direction
     - rad
   * - :math:`\alpha'`, :math:`\beta_1'`
     - flow and blade angles from the tangential direction
     - °
   * - :math:`\beta_g`, :math:`\delta`
     - gauging angle, deviation
     - rad
   * - :math:`\delta_{tip}`
     - tip clearance of the rotor blades
     - m
   * - :math:`\eta_{is}`
     - total-to-static isentropic efficiency
     - –
   * - :math:`\xi`
     - ratio of the inlet blade angle to the outlet flow angle, from the
       axial direction
     - –


Assumptions and range of validity
---------------------------------

- The turbine operates in steady state and exchanges no heat with the ambient.
- The flow at the mean radius represents the whole flow, and the mean radius
  is the same for every row.
- The inputs ``P_su`` and ``T_su`` form the static state at the inlet of the
  first stator, and the fluid enters at the inlet blade angle of that stator.
- Each row uses a single axial velocity, given by continuity at its outlet, for
  both its inlet and its outlet triangles.
- The mass flow rate and the speed are imposed, and the outlet pressure is a
  result. To reach an imposed outlet pressure, the user iterates on the mass
  flow rate or uses the map in mode ``"P_N"``.
- The model does not treat two-phase flow.

The loss correlations are empirical, so the predictions for a new geometry
remain estimates until they are compared with measurements. The outlet Mach
number correction of the profile loss applies up to :math:`M_2 = 1`, and the
profile loss correlation stops the calculation when :math:`|\xi| > 1.3`.

.. warning::

   The current version has the following defects, found on the example of the
   library (below).

   - The static enthalpy at the outlet of the exit row equals its initial
     value, so the outlet state, the power and the efficiency depend on this
     initial value. In the example, the exit row accounts for 1.65 kJ/kg of
     the 48.57 kJ/kg drop of enthalpy (3.4 %).
   - The trailing-edge loss :math:`Y_{te}` receives :math:`\beta_g` in degrees
     and takes its sine as if it were in radians. For the first stator of the
     example, :math:`Y_{te}` = 0.0015, whereas
     :math:`(t_{TE}/(o - t_{TE}))^2`, the value with :math:`s \sin\beta_g = o`,
     is 0.0196.
   - Because :math:`\delta` is positive, while the outlet blade angle is
     positive for the stators and negative for the rotors, the deviation
     reduces the turning of the rotors and increases that of the stators. In
     the first stator of the example the flow leaves at 64.99° for a blade
     angle of 64.56°.
   - The secondary and clearance losses use two different definitions of the
     mean flow angle :math:`\alpha_m'`, given above.


Inputs, parameters and outputs
------------------------------

The fluid is given twice, to the constructor, ``AxialTurbineMeanLine("CO2")``,
and as an input. The geometry of the rows is given with
``set_stage_parameters``, as lists with one value per stage: :math:`n + 1`
values for the stator quantities, the last one for the exit row, and
:math:`n + 1` values for the rotor quantities, the last one ``None``.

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
     - static pressure and temperature at the inlet
     - Pa, K
   * - ``m_dot``
     - mass flow rate
     - kg/s
   * - ``N_rot``
     - rotational speed
     - rpm
   * - ``P_ex``
     - outlet pressure, used only for the initial guess (optional)
     - Pa
   * - **Parameters**
     -
     -
   * - ``r_m``
     - mean radius, :math:`r_m`
     - m
   * - ``nStages``
     - number of stages, :math:`n`
     - –
   * - ``damping``
     - relaxation of the first fixed-point step, between 0 and 1
     - –
   * - ``delta_tip``
     - tip clearance of the rotor blades, :math:`\delta_{tip}`
     - m
   * - ``e_blade``
     - blade roughness, :math:`e`
     - m
   * - ``N_lw``, ``D_lw``
     - number and diameter of lashing wires, :math:`N_{lw}`, :math:`D_{lw}`
     - –, m
   * - ``solve_type``
     - ``"map"`` to solve from the performance map; any other value, or none,
       gives the mean-line solution
     - –
   * - ``map_mode``
     - ``"M_N"``, ``"P_N"`` or ``"P_M"``, with ``solve_type="map"``
     - –
   * - **Stage parameters**
     -
     -
   * - ``h_blade_S``, ``h_blade_R``
     - blade heights, :math:`b_S`, :math:`b_R`
     - m
   * - ``chord_S``, ``chord_R``
     - chords, :math:`c`
     - m
   * - ``pitch_S``, ``pitch_R``
     - pitches, :math:`s`
     - m
   * - ``o_S``, ``o_R``
     - throat openings, :math:`o`
     - m
   * - ``xhi_S1``, ``xhi_S2``, ``xhi_R1``, ``xhi_R2``
     - inlet and outlet blade angles of the stators and rotors, :math:`\chi`
     - rad
   * - ``t_blade_S``, ``t_blade_R``
     - maximum blade thicknesses, :math:`t_{max}`
     - m
   * - ``t_TE_S``, ``t_TE_R``
     - trailing-edge thicknesses, :math:`t_{TE}`
     - m
   * - ``R_c_S``, ``R_c_R``
     - radii of curvature of the suction surfaces, :math:`R_c`
     - m
   * - ``n_blade_S``, ``n_blade_R``
     - numbers of blades (not used by the solver)
     - –
   * - **Outputs**
     -
     -
   * - ``ex``
     - static state at the outlet of the exit row
     - SI
   * - ``W_dot``, ``W.W_dot``
     - power produced, :math:`\dot W`
     - W
   * - ``eta_is``
     - total-to-static isentropic efficiency, :math:`\eta_{is}`
     - –
   * - ``stages[i].static_states``, ``stages[i].total_states``
     - states at stations 1, 2 and 3 of stage ``i`` (keys ``'H'``, ``'S'``,
       ``'P'``, ``'D'``, ``'A'``, ``'V'``); after the rotor, the total states
       2 and 3 are relative to the rotor
     - SI
   * - ``stages[i].Vel_Tri_S``, ``stages[i].Vel_Tri_R``
     - velocities and angles of the stator and rotor triangles
     - m/s, rad
   * - ``stages[i].Y_vec_S``, ``stages[i].Y_vec_R``
     - loss coefficients by term (``'Y_tot'``, ``'Yp'``, ``'Ys'``, ``'Ycl'``,
       ``'Yte'``, ``'Yex'``, ``'Ysh'``, ``'Ylw'``)
     - –
   * - ``stages[i].eta_is_S``, ``stages[i].eta_is_R``
     - static-to-static isentropic efficiencies of the rows
     - –

The parameters ``mdot_rated``, ``DP_rated`` and ``N_rot_rated`` of the
example script are not used by the class; the script uses the rated values to
set the grid of the performance map.


Example
-------

The following example is the case ``"TCO2_ORC"`` of the example script of the
library, a seven-stage CO\ :sub:`2` turbine that expands 318.4 kg/s from
153.1 bar and 406.4 K at 2865 rpm:

.. code-block:: python

   from labothappy.component.expander.turbine_mean_line_Aungier import AxialTurbineMeanLine

   turb = AxialTurbineMeanLine("CO2")
   turb.set_inputs(fluid="CO2", P_su=15309670, T_su=406.4, m_dot=318.437,
                   N_rot=2864.775, P_ex=5220928)
   turb.set_parameters(r_m=0.209564, nStages=7, damping=0.3, delta_tip=4e-4,
                       e_blade=2e-6, N_lw=0, D_lw=0, solve_type="mean_line")
   # stator and rotor: the dictionaries turb_params["stator"] and
   # turb_params["rotor"] of the example script, one value per row
   turb.set_stage_parameters(**stator, **rotor)
   turb.solve()

   turb.W_dot    # 15.47e6 W
   turb.eta_is   # 0.887
   turb.ex.p     # 5.251e6 Pa
   turb.ex.T     # 319.0 K

The solution takes about one second. The outlet pressure, 52.51 bar, differs
from the 52.21 bar given as ``P_ex``, which serves only as an initial guess;
without ``P_ex`` the results are the same to the digits shown. Importing the
module requires the packages pandas, joblib, tqdm and pyswarms, although the
mean-line solution uses none of them. The file
``labothappy/component/examples/expander/turbine_mean_line_Aungier_example.py``
gives the complete geometry, and also generates and plots a performance map.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.expander.turbine_mean_line_Aungier.AxialTurbineMeanLine
