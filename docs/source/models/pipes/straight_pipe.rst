Straight pipe
=============

``StraightPipe`` computes the pressure drop in a straight pipe of circular
cross-section and the mass of fluid that the pipe contains, for a single-phase
or a two-phase flow. The pipe exchanges no heat, so the outlet enthalpy equals
the inlet enthalpy. Because the model evaluates all properties at the inlet,
one ``StraightPipe`` represents a pipe in which the pressure changes little; a
longer pipe is described as a chain of segments with the class ``Pipe``
presented in :doc:`index`.


Equations
---------

The model first computes the vapour quality :math:`x_{su}` of the fluid at the
inlet, from its specific enthalpy and its pressure. It applies the two-phase
equations when :math:`0 < x_{su} < 1` and the single-phase equations
otherwise, which includes subcooled liquids, superheated vapours and
supercritical fluids. In both cases, the outlet state follows from the
pressure drop :math:`\Delta P`:

.. math::

   P_{ex} = P_{su} - \Delta P, \qquad h_{ex} = h_{su}

where :math:`P_{su}` and :math:`h_{su}` are the pressure and the specific
enthalpy at the inlet, and :math:`P_{ex}` and :math:`h_{ex}` those at the
outlet.

Single-phase flow
~~~~~~~~~~~~~~~~~

The pressure drop is the sum of a friction loss and of the change in
hydrostatic pressure along the pipe:

.. math::

   \Delta P = f \, \frac{L}{D} \, \frac{\rho v^2}{2} + \rho \, g \, L \sin\theta

   v = \frac{\dot m}{\rho A}, \qquad A = \frac{\pi D^2}{4},
   \qquad Re = \frac{\rho v D}{\mu}

where :math:`f` is the Darcy friction factor, :math:`L` the length and
:math:`D` the inner diameter of the pipe, :math:`\rho` and :math:`\mu` the
density and the dynamic viscosity of the fluid at the inlet, :math:`v` its mean
velocity, :math:`\dot m` the mass flow rate, :math:`A` the cross-section,
:math:`Re` the Reynolds number, :math:`g` = 9.81 m/s² the gravitational
acceleration and :math:`\theta` the inclination of the pipe above the
horizontal, in the direction of the flow. The second term is therefore positive
when the fluid flows upwards and negative when it flows downwards.

By default, the friction factor follows the correlation of
:footcite:t:`churchill1977friction`, which covers the laminar, transitional and
turbulent regimes with a single expression:

.. math::

   f = 8 \left[ \left( \frac{8}{Re} \right)^{12}
       + \frac{1}{(a + b)^{1.5}} \right]^{1/12}

   a = \left[ 2.457 \, \ln \frac{1}{(7/Re)^{0.9} + 0.27 \, K/D} \right]^{16},
   \qquad
   b = \left( \frac{37530}{Re} \right)^{16}

where :math:`K` is the absolute roughness of the wall, and :math:`a` and
:math:`b` are intermediate terms of the correlation. The parameter
``one_phase_correlation`` selects another correlation among those of the
following table, which also gives the range of validity stated in the code.

.. list-table::
   :header-rows: 1
   :widths: 18 50 32

   * - ``one_phase_correlation``
     - Friction factor
     - Range of validity
   * - ``"Churchill"`` (default)
     - the equations above :footcite:p:`churchill1977friction`
     - all Reynolds numbers, rough walls
   * - ``"Swamee-Jain"``
     - :math:`f = 0.25 \left[\log_{10}\left(\frac{K}{3.7 D} + \frac{5.74}{Re^{0.9}}\right)\right]^{-2}`
       :footcite:p:`swamee1976explicit`
     - turbulent flow, :math:`Re \geq 4000`
   * - ``"Haaland"``
     - :math:`f = \left[-1.8 \log_{10}\left(\left(\frac{K}{3.75 D}\right)^{1.11} + \frac{6.9}{Re}\right)\right]^{-2}`
       :footcite:p:`haaland1983simple`; the original correlation has 3.7 in
       place of 3.75
     - :math:`4 \cdot 10^3 \leq Re \leq 10^8`,
       :math:`10^{-6} \leq K/D \leq 0.05`
   * - ``"Konakov"``
     - :math:`f = (1.8 \log_{10} Re - 1.5)^{-2}`
       :footcite:p:`khlapuk2021smooth`
     - smooth pipes, :math:`4 \cdot 10^3 \leq Re \leq 3 \cdot 10^6`
   * - ``"Petukhov"``
     - :math:`f = (0.79 \ln Re - 1.64)^{-2}` :footcite:p:`petukhov1970heat`
     - smooth pipes, :math:`3 \cdot 10^3 \leq Re \leq 5 \cdot 10^6`
   * - ``"Cheng-CO2"``
     - correlation for supercritical CO\ :sub:`2`, which distinguishes
       liquid-like, vapour-like and pseudo-boiling states of the fluid
       :footcite:p:`cheng2024sco2froude`
     - CO\ :sub:`2` only, 7.5 to 23.5 MPa, tubes of 10 mm

The Konakov, Petukhov and Cheng correlations ignore the roughness, and they
issue a warning when :math:`K > 0`.

Two-phase flow
~~~~~~~~~~~~~~

In a two-phase flow, the pressure drop is the sum of a friction loss, of an
acceleration term, which accounts for the change in velocity as the vapour
content of the flow changes, and of a hydrostatic term:

.. math::

   \Delta P = \Delta P_f + \Delta P_a + \Delta P_g

The model evaluates the properties of the saturated liquid (subscript
:math:`l`) and of the saturated vapour (subscript :math:`v`) at the inlet
pressure, and works with the mass flux :math:`G = \dot m / A` and the inlet
quality :math:`x = x_{su}`.

The parameter ``two_phase_correlation`` selects the friction correlation. By
default, the correlation of :footcite:t:`friedel1979improved` multiplies the
friction loss of the whole flow taken as liquid by a two-phase multiplier
:math:`\Phi^2`:

.. math::

   \Delta P_f = \Phi^2 \, \Delta P_{lo}, \qquad
   \Delta P_{lo} = f_{lo} \, \frac{L}{D} \, \frac{G^2}{2 \rho_l}

   \Phi^2 = E + \frac{3.24 \, F H}{Fr^{0.0454} \, We^{0.035}}

   E = (1-x)^2 + x^2 \, \frac{\rho_l \, f_{vo}}{\rho_v \, f_{lo}}, \qquad
   F = x^{0.78} (1-x)^{0.224}, \qquad
   H = \left( \frac{\rho_l}{\rho_v} \right)^{0.91}
       \left( \frac{\mu_v}{\mu_l} \right)^{0.19}
       \left( 1 - \frac{\mu_v}{\mu_l} \right)^{0.7}

   Fr = \frac{G}{\rho_m \sqrt{g D}}, \qquad We = \frac{G^2 D}{\sigma \rho_m}

   \rho_m = \left( \frac{\alpha_h}{\rho_v} + \frac{1-\alpha_h}{\rho_l} \right)^{-1},
   \qquad
   \alpha_h = \left( 1 + \frac{\rho_v}{\rho_l} \, \frac{1-x}{x} \right)^{-1}

where :math:`\Delta P_{lo}` is the friction loss of the whole flow taken as
liquid, :math:`f_{lo}` and :math:`f_{vo}` are the Churchill friction factors of
the whole flow taken as liquid and as vapour, at the Reynolds numbers
:math:`G D / \mu_l` and :math:`G D / \mu_v`, :math:`E`, :math:`F` and
:math:`H` are intermediate terms of the correlation, :math:`Fr` and :math:`We`
the Froude and Weber numbers, :math:`\sigma` the surface tension,
:math:`\rho_m` the mixture density used in these numbers, and
:math:`\alpha_h` the homogeneous void fraction, which is the share of the
cross-section occupied by vapour when both phases move at the same velocity.

With ``two_phase_correlation="MSH"``, the friction loss follows the
correlation of :footcite:t:`mullersteinhagen1986simple`, an empirical
interpolation between the whole flow taken as liquid and taken as vapour:

.. math::

   \Delta P_f = \left[ \Delta P_{lo} + 2 \, (\Delta P_{vo} - \Delta P_{lo}) \, x \right] (1-x)^{1/3}
                + \Delta P_{vo} \, x^3, \qquad
   \Delta P_{vo} = f_{vo} \, \frac{L}{D} \, \frac{G^2}{2 \rho_v}

where :math:`\Delta P_{vo}` is the friction loss of the whole flow taken as
vapour, and :math:`f_{lo}` and :math:`f_{vo}` follow here from the Swamee-Jain
correlation. The third value accepted by the correlation module,
``"Choi"``, needs the outlet state, which ``StraightPipe`` does not pass to
it; the model then stops with a ``TypeError``.

The acceleration and hydrostatic terms use the outlet quality
:math:`x_{ex}`, which the model computes at the inlet enthalpy and at the
pressure :math:`P_{su} - \Delta P_f`:

.. math::

   \Delta P_a = G^2 \left[ \varphi(x_{ex}) - \varphi(x_{su}) \right], \qquad
   \varphi(x) = \frac{x^2}{\rho_v \, \alpha_h} + \frac{(1-x)^2}{\rho_l \, (1-\alpha_h)}

   \Delta P_g = \rho_m(\bar x) \, g \, L \sin\theta, \qquad
   \bar x = \frac{x_{su} + x_{ex}}{2}

where :math:`\varphi` is the specific momentum flux of the mixture per unit of
:math:`G^2`, evaluated with the homogeneous void fraction at the quality
considered, and :math:`\rho_m(\bar x)` is the mixture density defined above,
evaluated at the mean quality :math:`\bar x`.

Charge
~~~~~~

The charge is the mass of fluid in the pipe. In a single-phase flow, the model
takes the mean of the inlet and outlet densities:

.. math::

   m_{ch} = A \, L \, \frac{\rho_{su} + \rho_{ex}}{2}

where :math:`\rho_{su}` and :math:`\rho_{ex}` are the densities at the inlet and
at the outlet. In a two-phase flow, it evaluates a void fraction :math:`\alpha`
at the inlet quality and computes

.. math::

   m_{ch} = A \, L \left( \frac{\alpha}{\rho_v} + \frac{1-\alpha}{\rho_l} \right)^{-1}

The parameter ``void_fraction_model`` selects the correlation for
:math:`\alpha`. The default, the correlation of
:footcite:t:`zivi1964voidfraction`, gives

.. math::

   \alpha = \left( 1 + S \, \frac{\rho_v}{\rho_l} \, \frac{1-x}{x} \right)^{-1},
   \qquad S = \left( \frac{\rho_l}{\rho_v} \right)^{1/3}

where :math:`S` is the slip ratio, the ratio of the velocity of the vapour to
that of the liquid. The other values are ``"Homogeneous"``, ``"Fauske"``,
``"Premoli"``, ``"Lockhart-Martinelli"``, ``"Hughmark"``, ``"Graham"``,
``"Armand-Treschev"``, ``"Bankoff"``, ``"Rouhani-Axelsson"``, ``"DIX"``,
``"Woldesemayat-Ghajar"`` and ``"Cioncolini-Thome"``; the module
``labothappy/correlations/void_fraction/void_fraction.py`` gives their
equations and sources. The void fraction affects the charge only: the
acceleration term always uses the homogeneous void fraction.

.. warning::

   Two expressions of the current version deviate from their physical
   definitions in two-phase flow, both in the shared function
   ``compute_two_phase_density``.

   The mass of fluid in a volume :math:`V` in which vapour occupies the
   fraction :math:`\alpha` is :math:`\left[\alpha \rho_v + (1-\alpha)\rho_l\right] V`.
   The model instead averages the specific volumes with the weights
   :math:`\alpha` and :math:`1-\alpha`, which underestimates the charge, the
   more so as the quality decreases. For R410A at 4 bar in the example below,
   the charge computed with the Zivi void fraction is 1.46 times too low at
   :math:`x = 0.9` (2.44 g instead of 3.57 g) and 8.8 times too low at
   :math:`x = 0.3` (2.72 g instead of 23.9 g). The same expression gives
   :math:`\rho_m`, which therefore differs from the homogeneous density
   :math:`\left[x/\rho_v + (1-x)/\rho_l\right]^{-1}` and underestimates the
   hydrostatic term :math:`\Delta P_g`.

   :footcite:t:`friedel1979improved` defines the Froude number as
   :math:`G^2 / (g D \rho_H^2)` and the Weber number as
   :math:`G^2 D / (\sigma \rho_H)`, with the homogeneous density
   :math:`\rho_H = \left[x/\rho_v + (1-x)/\rho_l\right]^{-1}`. The model uses
   :math:`\rho_m` in place of :math:`\rho_H`, and a Froude number that is the
   square root of Friedel's. In the example below, the friction loss with
   Friedel's definitions is 45.6 kPa at :math:`x = 0.9` and 17.3 kPa at
   :math:`x = 0.3`, against 49.9 kPa and 18.4 kPa for the model.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`A`
     - cross-section of the pipe
     - m²
   * - :math:`D`, :math:`L`
     - inner diameter and length of the pipe
     - m
   * - :math:`E`, :math:`F`, :math:`H`
     - intermediate terms of the Friedel correlation
     - –
   * - :math:`f`, :math:`f_{lo}`, :math:`f_{vo}`
     - Darcy friction factor; of the whole flow taken as liquid, as vapour
     - –
   * - :math:`Fr`, :math:`We`, :math:`Re`
     - Froude, Weber and Reynolds numbers
     - –
   * - :math:`G`
     - mass flux
     - kg/(m² s)
   * - :math:`g`
     - gravitational acceleration, 9.81
     - m/s²
   * - :math:`h`, :math:`P`
     - specific enthalpy, pressure
     - J/kg, Pa
   * - :math:`K`
     - absolute roughness of the wall
     - m
   * - :math:`m_{ch}`
     - charge, mass of fluid in the pipe
     - kg
   * - :math:`\dot m`
     - mass flow rate
     - kg/s
   * - :math:`S`
     - slip ratio
     - –
   * - :math:`v`
     - mean velocity
     - m/s
   * - :math:`x`, :math:`\bar x`
     - vapour quality, mean of the inlet and outlet qualities
     - –
   * - :math:`\alpha`, :math:`\alpha_h`
     - void fraction; homogeneous void fraction
     - –
   * - :math:`\Delta P`, :math:`\Delta P_f`, :math:`\Delta P_a`, :math:`\Delta P_g`
     - pressure drop; its friction, acceleration and hydrostatic parts
     - Pa
   * - :math:`\Delta P_{lo}`, :math:`\Delta P_{vo}`
     - friction loss of the whole flow taken as liquid, as vapour
     - Pa
   * - :math:`\theta`
     - inclination of the pipe above the horizontal, in the direction of the flow
     - °
   * - :math:`\mu`, :math:`\rho`, :math:`\sigma`
     - dynamic viscosity, density, surface tension
     - Pa s, kg/m³, N/m
   * - :math:`\rho_m`
     - mixture density used in :math:`Fr`, :math:`We` and :math:`\Delta P_g`
     - kg/m³
   * - :math:`\Phi^2`
     - two-phase friction multiplier
     - –
   * - :math:`\varphi`
     - specific momentum flux of the mixture per unit of :math:`G^2`
     - m³/kg

Subscripts :math:`su` and :math:`ex` denote the inlet and the outlet, and
:math:`l` and :math:`v` the saturated liquid and vapour.


Assumptions and range of validity
---------------------------------

- The flow is steady, fully developed and adiabatic.
- The pipe is straight, with a circular cross-section of constant diameter.
- All properties are evaluated at the inlet, except the outlet density used
  for the charge and the outlet quality used for the acceleration and
  hydrostatic terms.
- In a two-phase flow, the liquid and the vapour are saturated at the inlet
  pressure, and the void fraction and the friction multiplier are those of the
  inlet quality.

Because the properties do not vary along the pipe, the model is accurate only
when the pressure drop is small compared with the inlet pressure; the
correlation module advises mean properties above 5 % of the inlet pressure,
which a chain of shorter segments provides. Each friction correlation is valid
in the range given in the table above.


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
   * - ``L``
     - length, :math:`L`
     - m
   * - ``K``
     - absolute roughness, :math:`K` (0 if not given)
     - m
   * - ``theta``
     - inclination above the horizontal, :math:`\theta` (0 if not given)
     - °
   * - ``one_phase_correlation``
     - single-phase friction factor, see the table above (default
       ``"Churchill"``)
     - –
   * - ``two_phase_correlation``
     - two-phase friction loss, ``"Friedel"`` (default) or ``"MSH"``
     - –
   * - ``void_fraction_model``
     - void fraction for the two-phase charge (default ``"Zivi"``)
     - –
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
     - mass of fluid in the pipe, :math:`m_{ch}`
     - kg
   * - ``velocity``
     - mean velocity at the inlet, single-phase flow only
     - m/s
   * - ``quality``, ``void_fraction``
     - inlet quality and void fraction, two-phase flow only (``quality`` is
       ``None`` in single-phase flow)
     - –

``K`` and ``theta`` are listed as required parameters. When one of them is
missing, the model prints that it is not parametrized but still solves, with
the value 0. The names of the correlations are case-sensitive.


Example
-------

The following example computes the pressure drop of 0.1 kg/s of water at 3 bar
and 300 K in a smooth horizontal pipe of 2 m and 10 mm inner diameter:

.. code-block:: python

   from labothappy.component.pipe.straight_pipe import StraightPipe

   sp = StraightPipe()
   sp.set_inputs(fluid="Water", P_su=3e5, T_su=300.0, m_dot=0.1)
   sp.set_parameters(D=0.01, L=2.0, K=0.0, theta=0.0)
   sp.solve()

   sp.dP         # 4531 Pa
   sp.velocity   # 1.28 m/s, Reynolds number 14 900
   sp.charge     # 0.157 kg

A roughness of 45 μm raises the pressure drop to 5778 Pa, and the same pipe
set vertically with an upward flow (``theta=90``) loses 24 085 Pa. In a
two-phase flow, the model is used in the same way. With R410A at 4 bar and a
quality of 0.9, at 0.05 kg/s in the same pipe:

.. code-block:: python

   from CoolProp.CoolProp import PropsSI

   h_su = PropsSI("H", "P", 4e5, "Q", 0.9, "R410A")
   sp = StraightPipe()
   sp.set_inputs(fluid="R410A", P_su=4e5, h_su=h_su, m_dot=0.05)
   sp.set_parameters(D=0.01, L=2.0, K=0.0, theta=0.0)
   sp.solve()

   sp.dP       # 50 090 Pa
   sp.ex.x     # 0.907
   sp.charge   # 0.00244 kg, see the warning above

With ``two_phase_correlation="MSH"``, the pressure drop is 52 207 Pa. The file
``labothappy/component/examples/pipe/pipe_example.py`` uses this model through
the class ``Pipe``.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.pipe.straight_pipe.StraightPipe
