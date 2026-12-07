Drum separator
==============

``DrumSeparator`` estimates the share of the oil carried by a gas that a
vertical drum removes. In such a drum, also called a knock-out drum, the gas
rises slowly, and the oil droplets that fall faster than the gas rises settle
out by gravity. The model computes the size distribution of the droplets that
enter the drum, the terminal velocity of each droplet size, and the share of
the oil mass carried by the droplets that settle. The terminal velocity is the
velocity at which the drag of the gas on a falling droplet balances its weight
minus its buoyancy. The model computes no outlet state, and its results are
attributes of the object.


Equations
---------

Flow rates and velocities
~~~~~~~~~~~~~~~~~~~~~~~~~

The gas and the oil enter through one pipe and rise through the cross-section
of the drum:

.. math::

   \dot m_g = \rho_g \, \dot V_g

   \dot m_o = \rho_o \, \dot V_o

   u_g = \frac{\dot V_g + \dot V_o}{\pi BD^2/4}

   u_{in} = \frac{\dot V_g + \dot V_o}{\pi D_{in}^2/4}

where :math:`\dot V_g` and :math:`\dot V_o` are the volume flow rates of gas
and oil, :math:`\rho_g` the density of the gas, computed by CoolProp at its
supply temperature and pressure, :math:`\rho_o` the density of the oil,
:math:`\dot m_g` and :math:`\dot m_o` the mass flow rates, :math:`BD` the
diameter of the drum, :math:`D_{in}` the inner diameter of the inlet pipe,
:math:`u_g` the superficial velocity in the drum, which is the velocity the
flow would have if it filled the cross-section of the drum alone, and
:math:`u_{in}` the velocity in the inlet pipe.

Droplet sizes
~~~~~~~~~~~~~

The characteristic diameter of the droplets follows from the conditions in
the inlet pipe, with an expression that the source file takes from Eq. (13) of
:footcite:t:`kim2016oilseparator`:

.. math::

   d_1 = 7.43 \times 10^{-3} \, D_{in}
   \left(\frac{\sigma}{\rho_g \, D_{in} \, u_{in}}\right)^{0.5}
   \left(\frac{u_{in} \, D_{in}}{\nu_g}\right)^{0.1}

where :math:`d_1` is the characteristic droplet diameter, :math:`\sigma` the
surface tension of the oil and :math:`\nu_g` the kinematic viscosity of the
gas. The number of droplets follows a log-normal distribution of median
:math:`d_1`, and their mass is proportional to the cube of their diameter, so
the mass fraction density of the droplets is

.. math::

   f(d) \propto \frac{d^3}{d \, \ln\sigma_g \sqrt{2\pi}}
   \exp\left[-\frac{1}{2}\left(\frac{\ln(d/d_1)}{\ln\sigma_g}\right)^2\right]

   d_{mm} = \int d \, f(d) \, \mathrm{d}d

where :math:`d` is the droplet diameter, :math:`f` the share of the oil mass
per unit of droplet diameter, normalised so that its integral is 1,
:math:`\sigma_g = 2` the geometric standard deviation of the distribution, and
:math:`d_{mm}` the mass-mean diameter. The model evaluates :math:`f` at 50
diameters spaced logarithmically from :math:`0.01 \, d_1` to :math:`20 \, d_1`,
and computes the integrals by the trapezoidal rule.

Terminal velocity
~~~~~~~~~~~~~~~~~

The terminal velocity of each droplet follows from the balance of drag, weight
and buoyancy on a rigid sphere:

.. math::

   V_t = \sqrt{\frac{4 \, g \, d \, (\rho_o - \rho_g)}{3 \, C_D \, \rho_g}}

   C_D = \frac{24}{Re}\left(1 + 0.15 \, Re^{0.687}\right)
   \quad \text{if } Re \le 1000, \qquad C_D = 0.44 \quad \text{otherwise}

   Re = \frac{\rho_g \, V_t \, d}{\mu_g}

where :math:`V_t` is the terminal velocity, :math:`g = 9.81` m/s² the
acceleration of gravity, :math:`C_D` the drag coefficient, :math:`Re` the
Reynolds number of the droplet and :math:`\mu_g` the dynamic viscosity of the
gas. The drag coefficient is the correlation of Schiller and Naumann up to a
Reynolds number of 1000, and the constant of Newton's regime above
:footcite:p:`clift1978bubbles`. The model starts from the Stokes velocity
:math:`g \, d^2 (\rho_o - \rho_g)/(18 \, \mu_g)` and iterates, taking at each
step the mean of the previous and the new velocity, until the relative change
falls below 10⁻⁶ or 50 iterations have passed.

Separation efficiency
~~~~~~~~~~~~~~~~~~~~~

A droplet settles when its terminal velocity exceeds the superficial velocity
of the gas:

.. math::

   \eta(d) = 1 \quad \text{if } V_t(d) > u_g, \qquad \eta(d) = 0
   \quad \text{otherwise}

   \eta = \int \eta(d) \, f(d) \, \mathrm{d}d

   \dot m_{o,ex} = (1 - \eta) \, \dot m_o

where :math:`\eta(d)` is the grade efficiency, which is the share of the
droplets of diameter :math:`d` that the drum removes, :math:`\eta` the overall
efficiency and :math:`\dot m_{o,ex}` the mass flow rate of oil that leaves with
the gas. The model also reports the smallest diameter of the grid that it
removes, ``dp_100``, and the quantity ``x_ex_oil`` described in the warning
below.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`BD`, :math:`D_{in}`
     - diameter of the drum, inner diameter of the inlet pipe
     - m
   * - :math:`C_D`, :math:`Re`
     - drag coefficient and Reynolds number of a droplet
     - –
   * - :math:`d`, :math:`d_1`, :math:`d_{mm}`
     - droplet diameter, characteristic diameter, mass-mean diameter
     - m
   * - :math:`f`
     - mass fraction density of the droplets
     - 1/m
   * - :math:`g`
     - acceleration of gravity, 9.81
     - m/s²
   * - :math:`\dot m_g`, :math:`\dot m_o`, :math:`\dot m_{o,ex}`
     - mass flow rates of gas, of oil, and of oil leaving with the gas
     - kg/s
   * - :math:`u_g`, :math:`u_{in}`, :math:`V_t`
     - superficial velocity in the drum, velocity in the inlet pipe, terminal
       velocity
     - m/s
   * - :math:`\dot V_g`, :math:`\dot V_o`
     - volume flow rates of gas and oil
     - m³/s
   * - :math:`\eta(d)`, :math:`\eta`
     - grade efficiency, overall efficiency
     - –
   * - :math:`\mu_g`, :math:`\nu_g`
     - dynamic and kinematic viscosities of the gas
     - Pa s, m²/s
   * - :math:`\rho_g`, :math:`\rho_o`
     - densities of gas and oil
     - kg/m³
   * - :math:`\sigma`, :math:`\sigma_g`
     - surface tension of the oil, geometric standard deviation of the
       distribution
     - N/m, –


Assumptions and range of validity
---------------------------------

- The drum operates in steady state.
- Every droplet behaves as an isolated rigid sphere, and the droplets neither
  coalesce nor break up.
- A droplet settles if its terminal velocity exceeds the superficial velocity;
  the height of the drum and the re-entrainment of settled oil play no part.
- The density and the surface tension of the oil are constant. The model
  computes the viscosity of the oil at its supply temperature with the Walther
  equation of the standard ASTM D341, fitted on the two points of ``nu_oil``,
  but no result depends on it.

The source file takes the expression of :math:`d_1` from a model of a cyclone
oil separator, so its use for a drum is an extrapolation.

.. warning::

   The group :math:`\sigma/(\rho_g \, D_{in} \, u_{in})` in the expression of
   :math:`d_1` has the unit of a velocity, so :math:`d_1` changes with the
   system of units; the model evaluates it in SI units. In addition, the output
   ``x_ex_oil`` is the ratio of the oil to the gas mass flow rates at the
   outlet divided by 100, :math:`\dot m_{o,ex}/(100 \, \dot m_g)`, which is
   neither this ratio nor a percentage. In the example below, the ratio is
   1.25 × 10⁻³ and ``x_ex_oil`` is 1.25 × 10⁻⁵.


Inputs, parameters and outputs
------------------------------

Unlike the other components, ``DrumSeparator`` replaces all its inputs at each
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
   * - ``BD``
     - diameter of the drum, :math:`BD`
     - m
   * - ``D_in``
     - inner diameter of the inlet pipe, :math:`D_{in}`
     - m
   * - **Outputs**
     -
     -
   * - ``eta_total``
     - overall efficiency, :math:`\eta`
     - –
   * - ``mdot_ex_oil``
     - mass flow rate of oil leaving with the gas, :math:`\dot m_{o,ex}`
     - kg/s
   * - ``x_ex_oil``
     - :math:`\dot m_{o,ex}/(100 \, \dot m_g)`, see the warning above
     - –
   * - ``d1_val``, ``d_mm``, ``dp_100``
     - characteristic diameter, mass-mean diameter, smallest diameter removed
     - m
   * - ``u_g``, ``u_in``
     - superficial velocity in the drum, velocity in the inlet pipe
     - m/s
   * - ``drop_distrib_D``, ``drop_distrib_x``, ``eta_grade``, ``V_t``
     - diameters of the grid, :math:`f`, :math:`\eta(d)` and :math:`V_t` at
       these diameters
     - SI


Example
-------

The following example, taken from the end of the source file, sends 52 m³/h of
air at 1 bar and 313.15 K, carrying 0.65 L/h of oil, into a drum of 0.9 m
diameter through a pipe of 14.1 mm:

.. code-block:: python

   from labothappy.component.tank.drum_separator import DrumSeparator

   drum = DrumSeparator()
   drum.set_inputs(fluid_gas="Air", T_su_gas=313.15, P_su_gas=1e5, V_dot_gas=52 / 3600,
                   fluid_oil="Jet II", T_su_oil=313.15, P_su_oil=1e5,
                   V_dot_oil=0.65e-3 / 3600, rho_oil=1003.5,
                   nu_oil=[[313.15, 373.15], [27.6, 5.1]], sigma_oil=3e-3)
   drum.set_parameters(BD=0.9, D_in=0.0141)
   drum.solve()

   drum.u_g           # 0.0227 m/s
   drum.d1_val        # 14.6e-6 m
   drum.dp_100        # 28.6e-6 m
   drum.eta_total     # 0.889
   drum.mdot_ex_oil   # 2.01e-5 kg/s

The drum removes the droplets of 28.6 µm and larger, which carry 88.9 % of the
oil mass. The velocity in the inlet pipe is 92.5 m/s in this example; through
:math:`d_1`, it sets the size of the droplets and therefore the efficiency.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.tank.drum_separator.DrumSeparator
