Cyclone oil separator
=====================

``OilSeparator`` estimates the separation efficiency of a cyclone oil
separator, which removes the oil carried by the refrigerant at the discharge of
a compressor. In a cyclone, the gas enters a cylindrical body tangentially and
swirls, and the centrifugal force drives the oil droplets to the wall, where
they drain to the bottom. The model combines the method of Muschelknautz for
the velocities in a gas cyclone :footcite:p:`hoffmann2007cyclones` with
correlations for the droplet sizes and the cut size that the source file takes
from :footcite:t:`kim2016oilseparator`. It computes no outlet state, and its
results are attributes of the object.


Equations
---------

Loading and inlet velocity
~~~~~~~~~~~~~~~~~~~~~~~~~~

The gas and the oil enter together through the inlet pipe:

.. math::

   \dot m_g = \rho_g \, \dot V_g

   \dot m_o = \rho_o \, \dot V_o

   \mathrm{IL} = \frac{\dot m_o}{\dot m_g}

   \mathrm{LCR} = \frac{\dot m_o}{\dot m_o + \dot m_g}

   u_{in} = \frac{\dot V_g + \dot V_o}{\pi D_{in}^2/4}

where :math:`\dot V_g` and :math:`\dot V_o` are the volume flow rates of gas
and oil, :math:`\rho_g` the density of the gas, computed by CoolProp at its
supply temperature and pressure, :math:`\rho_o` the density of the oil,
:math:`\dot m_g` and :math:`\dot m_o` the mass flow rates, :math:`\mathrm{IL}`
the inlet loading, :math:`\mathrm{LCR}` the liquid circulation ratio,
:math:`D_{in}` the inner diameter of the inlet pipe and :math:`u_{in}` the
velocity in this pipe.

Tangential velocities
~~~~~~~~~~~~~~~~~~~~~

The swirl of the gas follows from the method of Muschelknautz
:footcite:p:`hoffmann2007cyclones`:

.. math::

   \xi = \frac{D_{in}}{R}

   \alpha = \frac{1}{\xi}\left\{1 - \sqrt{1 + 4\left[\left(\frac{\xi}{2}\right)^2
   - \frac{\xi}{2}\right]\sqrt{1 - \frac{(1 - \xi^2)(2\xi - \xi^2)}{1 + \mathrm{LCR}}}}\right\}

   u_{\theta w} = \frac{u_{in} \, R_{in}}{\alpha \, R}

   u_{\theta CS} = u_{\theta w} \, \frac{R}{R_x}

   u_{\theta m} = \sqrt{u_{\theta w} \, u_{\theta CS}}

where :math:`R = BD/2` is the radius of the body, :math:`BD` its diameter,
:math:`\xi` the ratio of the width of the inlet, taken as :math:`D_{in}`, to
the radius of the body, :math:`\alpha` the constriction coefficient, which
accounts for the contraction of the inlet jet as it enters the body,
:math:`u_{\theta w}` the tangential velocity at the wall,
:math:`u_{\theta CS}` the tangential velocity at the control surface, which is
the imaginary cylinder that extends the gas outlet pipe downwards, and
:math:`u_{\theta m}` the geometric mean of these two velocities. The model
takes the radius :math:`R_{in}` at which the inlet jet enters and the radius
:math:`R_x` of the gas outlet pipe both equal to :math:`D_{in}/2`. The relation
between :math:`u_{\theta CS}` and :math:`u_{\theta w}` conserves the angular
momentum of the gas, so it neglects the friction on the walls.

Cut size and droplet sizes
~~~~~~~~~~~~~~~~~~~~~~~~~~

The cut size and the characteristic droplet diameter follow from correlations
that the source file takes from :footcite:t:`kim2016oilseparator`:

.. math::

   d_{50} = 5.18 \, \frac{\mu_g^{0.375} \, \rho_g^{0.25} \, u_{in}^{0.875}}
   {\left[(\rho_o - \rho_g) \, u_{\theta CS}^2 / R_x\right]^{0.625}}
   \left(\frac{BD_{ref}}{BD}\right)^{0.97}
   \left(\frac{BH_{ref}}{BH}\right)^{0.97}

   d_1 = 7.43 \times 10^{-3} \, D_{in}
   \left(\frac{\sigma}{\rho_g \, D_{in} \, u_{\theta m}}\right)^{0.5}
   \left(\frac{u_{\theta m} \, D_{in}}{\nu_g}\right)^{0.1}

where :math:`d_{50}` is the cut size, which is the droplet diameter that the
cyclone removes with an efficiency of one half, :math:`\mu_g` and
:math:`\nu_g` the dynamic and kinematic viscosities of the gas, :math:`BH` the
height of the body, :math:`BD_{ref}` and :math:`BH_{ref}` the diameter and the
height of a reference separator, :math:`d_1` the characteristic droplet
diameter and :math:`\sigma` the surface tension of the oil. The droplets follow
the same distribution as in the :doc:`drum separator <drum_separator>`, a
log-normal distribution in number of median :math:`d_1` and geometric standard
deviation 2, weighted by the cube of the diameter. This distribution gives the
mass fraction density :math:`f(d)` of the droplets and their mass-mean
diameter :math:`d_{mm}`.

Separation efficiency
~~~~~~~~~~~~~~~~~~~~~

The grade efficiency rises with the droplet diameter around the cut size, and
the overall efficiency accounts for the oil that separates at the inlet when
the loading is high:

.. math::

   \eta(d) = \frac{1}{1 + (d_{50}/d)^3}

   \eta_c = \int \eta(d) \, f(d) \, \mathrm{d}d

   k = 0.07 - 0.16 \ln \mathrm{IL}

   \mathrm{LL} = 0.0078 \, \frac{d_{50}}{d_{mm}} \, (10 \, \mathrm{IL})^{k}

   \eta = \eta_c \quad \text{if } \mathrm{IL} < \mathrm{LL}

   \eta = \left(1 - \frac{\mathrm{LL}}{\mathrm{IL}}\right)
   + \frac{\mathrm{LL}}{\mathrm{IL}} \, \eta_c
   \quad \text{if } \mathrm{IL} \ge \mathrm{LL}

where :math:`d` is the droplet diameter, :math:`\eta(d)` the grade efficiency,
which is the share of the droplets of diameter :math:`d` that the cyclone
removes, :math:`\eta_c` the efficiency of the cyclone on the droplets,
:math:`\mathrm{LL}` the limit loading, :math:`k` its exponent and :math:`\eta`
the overall efficiency. The limit loading is the inlet loading that the swirl
can carry. Above it, the excess oil separates as soon as it enters the body,
and only the share :math:`\mathrm{LL}/\mathrm{IL}` of the oil reaches the
vortex.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`BD`, :math:`BH`
     - diameter and height of the body
     - m
   * - :math:`BD_{ref}`, :math:`BH_{ref}`
     - diameter and height of the reference separator
     - m
   * - :math:`D_{in}`
     - inner diameter of the inlet pipe
     - m
   * - :math:`d`, :math:`d_1`, :math:`d_{50}`, :math:`d_{mm}`
     - droplet diameter, characteristic diameter, cut size, mass-mean
       diameter
     - m
   * - :math:`f`
     - mass fraction density of the droplets
     - 1/m
   * - :math:`\mathrm{IL}`, :math:`\mathrm{LL}`
     - inlet loading, limit loading
     - –
   * - :math:`\mathrm{LCR}`
     - liquid circulation ratio
     - –
   * - :math:`\dot m_g`, :math:`\dot m_o`
     - mass flow rates of gas and oil
     - kg/s
   * - :math:`R`, :math:`R_{in}`, :math:`R_x`
     - radius of the body, radius of the inlet jet, radius of the gas outlet
       pipe
     - m
   * - :math:`u_{in}`
     - velocity in the inlet pipe
     - m/s
   * - :math:`u_{\theta w}`, :math:`u_{\theta CS}`, :math:`u_{\theta m}`
     - tangential velocities at the wall and at the control surface, and their
       geometric mean
     - m/s
   * - :math:`\dot V_g`, :math:`\dot V_o`
     - volume flow rates of gas and oil
     - m³/s
   * - :math:`\alpha`
     - constriction coefficient
     - –
   * - :math:`\eta(d)`, :math:`\eta_c`, :math:`\eta`
     - grade efficiency, efficiency of the cyclone, overall efficiency
     - –
   * - :math:`\mu_g`, :math:`\nu_g`
     - dynamic and kinematic viscosities of the gas
     - Pa s, m²/s
   * - :math:`\rho_g`, :math:`\rho_o`
     - densities of gas and oil
     - kg/m³
   * - :math:`\sigma`
     - surface tension of the oil
     - N/m
   * - :math:`\xi`
     - ratio of the inlet width to the radius of the body
     - –


Assumptions and range of validity
---------------------------------

- The separator operates in steady state.
- The radius of the inlet jet and the radius of the gas outlet pipe both equal
  the radius of the inlet pipe.
- The angular momentum of the gas is conserved between the wall and the
  control surface, without wall friction.
- The droplet sizes follow a log-normal distribution with a geometric standard
  deviation of 2.
- The density and the surface tension of the oil are constant. The model
  computes the viscosity of the oil at its supply temperature with the Walther
  equation of the standard ASTM D341, fitted on the two points of ``nu_oil``,
  but no result depends on it.

The model has been compared only with the measurements described under
Validation, on R410A and a PVE oil.

.. warning::

   The group :math:`\sigma/(\rho_g \, D_{in} \, u_{\theta m})` in the
   expression of :math:`d_1` has the unit of a velocity, so :math:`d_1` changes
   with the system of units; the model evaluates it in SI units.


Inputs, parameters and outputs
------------------------------

Unlike the other components, ``OilSeparator`` replaces all its inputs at each
call of ``set_inputs``, so all the inputs must be given in a single call. The
model does not check its inputs and parameters before it solves.

.. list-table::
   :header-rows: 1
   :widths: 22 58 20

   * - Name
     - Meaning
     - Unit
   * - **Inputs**
     -
     -
   * - ``fluid_gas``
     - gas, by its CoolProp name
     - –
   * - ``T_su_gas``, ``P_su_gas``
     - temperature and pressure of the gas
     - K, Pa
   * - ``V_dot_gas``
     - volume flow rate of gas, :math:`\dot V_g`
     - m³/s
   * - ``fluid_oil``
     - name of the oil, used as a label only
     - –
   * - ``T_su_oil``
     - temperature of the oil, used only for its viscosity
     - K
   * - ``P_su_oil``
     - pressure of the oil, stored but not used
     - Pa
   * - ``V_dot_oil``
     - volume flow rate of oil, :math:`\dot V_o`
     - m³/s
   * - ``rho_oil``
     - density of the oil, :math:`\rho_o`
     - kg/m³
   * - ``nu_oil``
     - two temperatures and the kinematic viscosities of the oil at these
       temperatures, ``[[T1, T2], [nu1, nu2]]``
     - K, cSt
   * - ``sigma_oil``
     - surface tension of the oil, :math:`\sigma`
     - N/m
   * - **Parameters**
     -
     -
   * - ``BD``, ``BH``
     - diameter and height of the body, :math:`BD`, :math:`BH`
     - m
   * - ``D_in``
     - inner diameter of the inlet pipe, :math:`D_{in}`
     - m
   * - ``BD_ref``, ``BH_ref``
     - diameter and height of the reference separator (0.085 m and 0.220 m in
       the source file)
     - m
   * - ``S``, ``IP``
     - length of the gas outlet pipe and position of the inlet from the top;
       listed as parameters but not used
     - m
   * - **Outputs**
     -
     -
   * - ``eta_total``
     - overall efficiency, :math:`\eta`
     - –
   * - ``d50_val``, ``d1_val``, ``d_mm``
     - cut size, characteristic diameter, mass-mean diameter
     - m
   * - ``IL``, ``LL``, ``LCR``
     - inlet loading, limit loading, liquid circulation ratio
     - –
   * - ``frac_immediate``
     - share of the oil that separates at the inlet,
       :math:`1 - \mathrm{LL}/\mathrm{IL}`, or 0 below the limit loading
     - –
   * - ``regime``
     - text that states whether the limit loading is exceeded
     - –
   * - ``alpha``, ``velocity_data``
     - :math:`\alpha`, and a dictionary of the velocities (``u_inlet``,
       ``u_theta_w``, ``u_theta_CS``, ``u_theta_m``)
     - –, m/s
   * - ``drop_distrib_D``, ``drop_distrib_x``, ``eta_grade``
     - diameters of the grid, :math:`f` and :math:`\eta(d)` at these
       diameters
     - SI

The methods ``plot_grade_efficiency()`` and ``plot_droplet_distribution()``
draw :math:`\eta(d)` and :math:`f(d)` after a solution, and
``plot_efficiency_vs_loading(Q_gas_values, Q_liq_values)`` draws the overall
efficiency against the inlet loading, for gas flow rates in m³/h and oil flow
rates in L/h.


Example
-------

The following example computes the reference point of the measurements of
:footcite:t:`kim2016oilseparator`, as the source file describes it. It sends
90 g/s of R410A at 28.1 bar and 79.9 °C, carrying a polyvinyl ether (PVE) oil
at a liquid circulation ratio of 3 %, into a separator of 85 mm diameter and
220 mm height, through an inlet pipe of 14.1 mm:

.. code-block:: python

   from CoolProp.CoolProp import PropsSI
   from labothappy.component.tank.oil_separator import OilSeparator

   T, P = 353.05, 2809.8e3
   rho_gas = PropsSI("D", "T", T, "P", P, "R410A")
   m_gas, m_oil = 0.090, 0.090 * 0.03 / 0.97

   sep = OilSeparator()
   sep.set_inputs(fluid_gas="R410A", T_su_gas=T, P_su_gas=P, V_dot_gas=m_gas / rho_gas,
                  fluid_oil="PVE", T_su_oil=T, P_su_oil=P, V_dot_oil=m_oil / 1003.5,
                  rho_oil=1003.5, nu_oil=[[313.15, 373.15], [27.6, 5.1]], sigma_oil=3e-3)
   sep.set_parameters(BD=0.085, BH=0.220, D_in=0.0141, S=0.120, IP=0.030,
                      BD_ref=0.085, BH_ref=0.220)
   sep.solve()

   sep.d50_val     # 50.2e-6 m
   sep.d1_val      # 9.14e-6 m
   sep.IL          # 0.0309
   sep.LL          # 0.00402
   sep.eta_total   # 0.919

Because the inlet loading exceeds the limit loading, 87 % of the oil separates
at the inlet, whereas the cyclone removes 38 % of the oil that reaches the
vortex. The end of the source file gives a second example, with air and a
separator of 150 mm diameter.


Validation
----------

The end of the source file contains a script, run when ``case_study`` is set
to a value other than ``"Simu"``, that compares the model with the
measurements of :footcite:t:`kim2016oilseparator` on R410A and PVE oil. These
cover five geometries, with body diameters from 85 to 120 mm and body heights
from 220 to 300 mm, gas flow rates from 30 to 150 g/s, liquid circulation
ratios from 1.5 to 4.5 %, and two inlet states, 26.1 bar and 70.0 °C, and
28.1 bar and 79.9 °C.

Run with the current code, the model reproduces two of the trends that the
script expects from the paper. Its efficiency rises with the liquid
circulation ratio, from 91.6 % at 1.5 % to 92.6 % at 4.5 % for 90 g/s, and
with the size of the body, from 91.9 % for the reference geometry to 93.9 and
95.3 % for diameters of 102 and 120 mm, and to 93.9 and 95.3 % for heights of
260 and 300 mm. It does not reproduce two others. Its efficiency falls
steadily with the gas flow rate, from 92.3 % at 30 g/s to 91.7 % at 150 g/s,
whereas the script expects a minimum near 90 g/s. Its efficiency is also
higher at 70.0 °C, 92.4 %, than at 79.9 °C, 91.9 %, whereas the script expects
the reverse. At the reference point, the efficiency of 91.9 % lies below the
band of 94 to 100 % that the script attributes to the predictions of the
paper.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.tank.oil_separator.OilSeparator
