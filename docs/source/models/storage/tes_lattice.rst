Phase-change material with a metal lattice
==========================================

The module ``TES_lattice`` models a latent heat storage module of the CEA
Grenoble, in which a phase-change material, which stores heat as it melts and
releases it as it solidifies, fills an aluminium lattice of open cells cast
around 16 tubes. A heat transfer fluid flows through the tubes and charges or
discharges the store. The lattice raises the thermal conductivity of the
filled volume, which is low for the phase-change material alone;
:footcite:t:`yvernault2026lattice` characterised an exchanger of this type by
experiment and simulation. The model is transient and one-dimensional. It
follows, time step after time step, the temperature of the material in
successive meshes along the flow.

The module defines three classes. ``TES_step`` is the component: it computes
one time step and keeps the current state of the store. ``TES_lattice``
records the successive steps of a ``TES_step``, saves them and plots them.
``TES_simulation`` runs a complete charge or discharge of the store alone,
with a constant or a time-varying supply of fluid, and sizes the number of
modules. Users who study the store alone call ``TES_simulation``; a dynamic
cycle model calls ``TES_step`` directly.


Equations
---------

Discretisation
~~~~~~~~~~~~~~

A store consists of :math:`n_{ser}` modules in series and :math:`n_{par}` in
parallel. Each module holds :math:`n_t` tubes of length :math:`L_t`, connected
in :math:`n_{pass}` passes, so that the fluid crosses a module through
:math:`n_t / n_{pass}` parallel branches of :math:`n_{pass}` tubes. The model
assumes that all branches behave alike and simulates one of them, divided into
meshes along the flow:

.. math::

   n_{br} = \frac{n_t \, n_{par}}{n_{pass}}, \qquad
   N_x = n_{seg} \, n_{ser}, \qquad
   \ell = \frac{L_t \, n_{pass}}{n_{seg}}, \qquad
   \dot m_{br} = \frac{\dot m}{n_{br}}

where :math:`n_{br}` is the number of branches of the whole store,
:math:`n_{seg}` the number of meshes per module, :math:`N_x` the number of
meshes of a branch, :math:`\ell` the length of a mesh, :math:`\dot m` the mass
flow rate of fluid entering the store and :math:`\dot m_{br}` that of one
branch.

Equivalent material
~~~~~~~~~~~~~~~~~~~

In each mesh :math:`i`, the phase-change material, the lattice and, by
default, the shell of the module form one equivalent material at a single
temperature :math:`T_i`. Its mass per mesh and its specific heat capacity are

.. math::

   m_i = \left( m_{PCM} + m_{lat} + m_{sh} \right) \frac{n_{pass} \, n_{ser}}{n_t \, N_x},
   \qquad
   m_{PCM} = V_{PCM} \, \frac{\rho_s + \rho_l}{2}

   c_{eq}(T) = \frac{m_{PCM} \, c_{PCM}(T) + m_{lat} \, c_{Al} + m_{sh} \, c_{sh}}
                    {m_{PCM} + m_{lat} + m_{sh}}

where :math:`m_{PCM}`, :math:`m_{lat}` and :math:`m_{sh}` are the masses of
phase-change material, of lattice and of shell in one module (:math:`m_{sh} = 0`
unless ``shell_capacity="local"``), :math:`V_{PCM}` the volume of material in
one module, :math:`\rho_s` and :math:`\rho_l` its densities as a solid and as a
liquid, and :math:`c_{Al}` and :math:`c_{sh}` the specific heat capacities of
aluminium and of the shell.

The latent heat enters through an apparent heat capacity, which adds to the
sensible heat capacity a Gaussian peak whose area is the latent heat:

.. math::

   c_{PCM}(T) = c_b(T) + \frac{\Delta h_{lat}}{\sigma \sqrt{2\pi}}
                \exp\left( -\frac{(T - T_m)^2}{2 \sigma^2} \right),
   \qquad \sigma = 2 \;\text{K}

   h_{eq}(T) = \int_{T_m - 175\,\text{K}}^{T} c_{eq}(\tau) \, d\tau

where :math:`T_m` is the melting temperature, :math:`\Delta h_{lat}` the latent
heat, :math:`\sigma` the width of the peak, and :math:`c_b` the sensible heat
capacity, equal to :math:`c_s` below :math:`T_m - 6` K, to :math:`c_l` above
:math:`T_m + 6` K, and linear in between. The model tabulates the specific
enthalpy :math:`h_{eq}` of the equivalent material between
:math:`T_m - 175` K and :math:`T_m + 175` K, and converts enthalpy into
temperature by linear interpolation in this table.

Heat transfer between the fluid and the material
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Around each tube, the material is represented by an annulus. Over a length
:math:`\ell_s` of tube, four resistances in series separate the fluid from the
mean temperature of the material:

.. math::

   R = \frac{1}{2\pi \, r_i \, \ell_s \, \alpha}
       + \frac{\ln(r_t / r_i)}{2\pi \, \lambda_t \, \ell_s}
       + \frac{\ln(r_a / r_t)}{2\pi \, \lambda_{Al} \, \ell_s}
       + R_1 + R_m

   R_1 = \frac{1}{4\pi \, \lambda_{eq} \, \ell_s}
         \left( \frac{2 r_p^2}{r_p^2 - r_a^2} \ln\frac{r_p}{r_a} - 1 \right)

   R_m = \frac{1}{8\pi \, \lambda_{eq} \, \ell_s \, (r_p^2 - r_a^2)}
         \left( -r_p^2 - r_a^2 + \frac{4 r_a^2 r_p^2}{r_p^2 - r_a^2} \ln\frac{r_p}{r_a} \right)

where :math:`\alpha` is the convective heat transfer coefficient inside the
tube, :math:`r_i` and :math:`r_t` the inner and outer radii of the tube,
:math:`r_a` the outer radius of its aluminium coating, :math:`r_p` the outer
radius of the annulus, :math:`\lambda_t` and :math:`\lambda_{Al}` the
thermal conductivities of the tube and of aluminium, and :math:`\lambda_{eq}`
that of the equivalent material. The first three terms are the convection in
the tube and the conduction through the tube and the coating. :math:`R_1` and
:math:`R_m` come from the lumped-parameter model of
:footcite:t:`katsuno2023lumped`; their sum is the resistance between the inner
surface and the mean temperature of an annulus that generates heat uniformly
and whose outer surface is adiabatic. The default thickness of the annulus,
:math:`r_p - r_a` = 58.9 mm, gives it the cross-section of one tube's share of
the 0.5 m × 0.5 m module, less the coated tube.

The coefficient :math:`\alpha` follows from the parameter ``htc_correlation``.
With ``"Gnielinski"``, the default, and a single-phase fluid,

.. math::

   Nu = 3.657 + \frac{0.0677 \, (Re \, Pr \, D_i/\ell)^{1.33}}
                     {1 + 0.1 \, Pr \, (Re \, D_i/\ell)^{0.3}}
   \quad \text{if} \; Re < 2300

   Nu = \frac{(f/8)(Re - 1000) \, Pr}{1 + 12.7 \sqrt{f/8} \, (Pr^{2/3} - 1)}
        \left[ 1 + \left( \frac{D_i}{\ell} \right)^{2/3} \right],
   \qquad f = (1.82 \log_{10} Re - 1.64)^{-2}
   \quad \text{otherwise}

   \alpha = \frac{Nu \, \lambda_f}{D_i}, \qquad
   Re = \frac{4 \, \dot m_{br}}{\pi D_i \, \mu}, \qquad
   Pr = \frac{c_p \, \mu}{\lambda_f}

where :math:`Nu`, :math:`Re` and :math:`Pr` are the Nusselt, Reynolds and
Prandtl numbers, :math:`D_i = 2 r_i` the inner diameter of the tube,
:math:`f` a friction factor, and :math:`\mu`, :math:`c_p` and
:math:`\lambda_f` the viscosity, the specific heat capacity and the thermal
conductivity of the fluid. The second expression is the correlation of
:footcite:t:`gnielinski1975neue`; the function ``gnielinski_pipe_htc`` also
contains a Sieder-Tate expression for :math:`Re > 10^4`, which this expression
overwrites. With ``"Hausen"``,

.. math::

   Nu = 0.116 \left[ 1 + \left( \frac{D_i}{\ell} \right)^{2/3} \right]
        \left( Re^{2/3} - 125 \right) Pr^{1/3}
        \left( \frac{\mu}{\mu_w} \right)^{0.14}

where :math:`\mu_w` is the viscosity of the fluid at the wall temperature.
When the fluid is a two-phase mixture, :math:`\alpha` comes from the function
``horizontal_tube_internal_condensation`` of the correlation module, in charge
as in discharge. The model computes the wall temperature
:math:`T_w = T - \dot Q_s / (\alpha \, \pi D_i \, \ell_s)` iteratively, for the
viscosity at the wall and the two-phase coefficient.

Profile of the fluid along a mesh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The model divides each mesh into :math:`n_s` sub-segments of length
:math:`\ell_s = \ell / n_s` and integrates the enthalpy of the fluid along them
with the midpoint rule, which evaluates the heat flow rate of each sub-segment
at the enthalpy that the fluid reaches halfway along it:

.. math::

   \dot Q_s(h) = \frac{T(h) - T_i}{R(\ell_s)}

   h_{k+1/2} = h_k - \frac{\dot Q_s(h_k)}{2 \, \dot m_{br}}, \qquad
   h_{k+1} = h_k - \frac{\dot Q_s(h_{k+1/2})}{\dot m_{br}}

   \dot Q_i = \dot m_{br} \, (h_{in,i} - h_{out,i})

where :math:`h` is the specific enthalpy of the fluid, :math:`T(h)` its
temperature, :math:`\dot Q_s` the heat flow rate from the fluid to the material
in a sub-segment, :math:`k` the index of the sub-segment, and :math:`\dot Q_i`
the heat flow rate given by the fluid to mesh :math:`i`, between its inlet
enthalpy :math:`h_{in,i}` and its outlet enthalpy :math:`h_{out,i}`. The
fluid cannot cross the temperature of the material, so its enthalpy is limited
to :math:`h(P, T_i)`, and a fluid within 0.1 K of :math:`T_i` exchanges no
heat. :math:`\dot Q_i` is positive when the fluid is hotter than the material,
which then charges, and negative otherwise; the mode is decided mesh by mesh.

Time integration and heat losses
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The fluid profile of a step uses the temperatures of the material at the
beginning of the step, and the enthalpy of the material advances with an
explicit Euler scheme:

.. math::

   h_{eq,i}^{n+1} = h_{eq,i}^{n} + \frac{\left( \dot Q_i - \dot Q_{loss,i} \right) \Delta t}{m_i}

   \dot Q_{loss,i} = \frac{UA_{amb} \, n_{ser} \, n_{par} \, (\bar T^n - T_{amb})}{n_{br} \, N_x}

   \dot Q = n_{br} \sum_{i=1}^{N_x} \dot Q_i, \qquad
   \dot Q_{loss} = UA_{amb} \, n_{ser} \, n_{par} \, (\bar T^n - T_{amb})

where :math:`n` is the index of the time step, :math:`\Delta t` the time step,
:math:`UA_{amb}` the heat transfer conductance between the material of one
module and the ambient, :math:`\bar T^n` the mean temperature of the meshes,
:math:`T_{amb}` the ambient temperature, :math:`\dot Q` the heat flow rate
given by the fluid to the whole store and :math:`\dot Q_{loss}` the heat flow
rate lost by the store to the ambient. The losses treat the whole store as one
body at :math:`\bar T^n` and are shared equally by all the meshes.

The parameter ``shell_capacity`` sets how the heat capacity of the shell
enters. With ``"local"``, the default, the shell is part of the equivalent
material of each mesh, as above. With ``"mean"``, the shell stays at the mean
temperature :math:`\bar T`. After the Euler step, the model then takes the
same heat :math:`C_{sh,i} X` from every mesh, where :math:`X` is the rise of
:math:`\bar T` over the step, found by solving

.. math::

   \frac{1}{N_x} \sum_{i=1}^{N_x} T\!\left( h_{eq,i}^{*} - \frac{C_{sh,i} X}{m_i} \right) - \bar T^n = X,
   \qquad
   C_{sh,i} = \frac{m_{shell} \, c_{sh} \, n_{ser} \, n_{par}}{n_{br} \, N_x}

where :math:`h_{eq,i}^{*}` is the enthalpy given by the Euler step,
:math:`C_{sh,i}` the heat capacity of the shell per mesh and
:math:`m_{shell}` the mass of the shell of one module. With ``None``, the shell
is ignored. In the example below, the modes ``"local"`` and ``"mean"`` give the
same outlet temperature at the end of the charge within 0.003 K.

Simulation of the store alone
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``TES_simulation.simulate`` starts from a uniform temperature of the material
and supplies fluid at a constant temperature and flow rate. With
``bypass_on=True``, part of the flow bypasses the store, so that the mixture
of the bypass and of the outlet of the store stays at a target temperature
:math:`T_{target}`. At each step, the flow through the store relaxes towards
the flow that would give this temperature with the outlet of the previous
step:

.. math::

   \dot m_{TES} \leftarrow \frac{1}{2} \dot m_{TES}
     + \frac{1}{2} \min\left( \dot m, \, \max\left( 0, \;
       \dot m \, \frac{h_{su} - h_{target}}{h_{su} - h_{ex,TES}} \right) \right)

where :math:`\dot m_{TES}` is the flow rate through the store, :math:`h_{su}`
the enthalpy of the supply, :math:`h_{target}` that of the fluid at
:math:`T_{target}` and :math:`h_{ex,TES}` the outlet enthalpy of the store.
``simulate_measured`` imposes instead a supply that varies in time, for
instance measured, interpolated linearly at the beginning of each step.

``TES_sizing`` searches for the smallest store that meets a target. It first
estimates the number of modules,
:math:`N_{th} = \lceil Q_{design} / (m_{th} \, [h_{eq}(T_{max}) - h_{eq}(T_{min})]) \rceil`,
where :math:`Q_{design}` is the energy to store, :math:`m_{th}` the mass of
equivalent material of one module, and :math:`T_{min}` and :math:`T_{max}` the
extreme temperatures of the fluid. It then simulates configurations of
:math:`N` = 1.55 to 1.75 :math:`N_{th}` modules, arranged as
:math:`n_{par} = \max(1, \operatorname{round}(k \sqrt N))` in parallel and
:math:`n_{ser} = \lceil N / n_{par} \rceil` in series, with :math:`k` from 0.4
to 0.7. It keeps the smallest number of modules for which the outlet
temperature of the store at the end of the period has not yet reached
:math:`T_{target}`, which means below it in charge and above it in discharge.

Nomenclature
~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 25 57 18

   * - Symbol
     - Meaning
     - Unit
   * - :math:`c_b`, :math:`c_s`, :math:`c_l`
     - sensible specific heat capacity of the material; as a solid; as a liquid
     - J/(kg K)
   * - :math:`c_{eq}`, :math:`c_{PCM}`
     - specific heat capacity of the equivalent material; apparent one of the
       phase-change material
     - J/(kg K)
   * - :math:`c_{Al}`, :math:`c_{sh}`
     - specific heat capacities of aluminium and of the shell
     - J/(kg K)
   * - :math:`D_i`
     - inner diameter of a tube
     - m
   * - :math:`h`, :math:`h_{eq}`
     - specific enthalpy of the fluid; of the equivalent material
     - J/kg
   * - :math:`L_t`, :math:`\ell`, :math:`\ell_s`
     - length of a tube, of a mesh, of a sub-segment
     - m
   * - :math:`m_i`
     - mass of equivalent material in mesh :math:`i`
     - kg
   * - :math:`m_{PCM}`, :math:`m_{lat}`, :math:`m_{sh}`, :math:`m_{shell}`
     - masses of material, lattice and shell in one module (:math:`m_{sh}`
       counts the shell only if ``shell_capacity="local"``)
     - kg
   * - :math:`\dot m`, :math:`\dot m_{br}`, :math:`\dot m_{TES}`
     - flow rate entering the store; through one branch; through the store
       when part of it bypasses the store
     - kg/s
   * - :math:`N_x`, :math:`n_s`, :math:`n_{seg}`
     - meshes per branch, sub-segments per mesh, meshes per module
     - –
   * - :math:`n_{br}`, :math:`n_t`, :math:`n_{pass}`
     - branches of the store, tubes per module, passes per module
     - –
   * - :math:`n_{ser}`, :math:`n_{par}`
     - modules in series and in parallel
     - –
   * - :math:`\dot Q_i`, :math:`\dot Q_s`, :math:`\dot Q_{loss,i}`
     - heat flow rate from the fluid to mesh :math:`i`; to the material of a
       sub-segment; lost by mesh :math:`i`
     - W
   * - :math:`\dot Q`, :math:`\dot Q_{loss}`
     - heat flow rate from the fluid to the store; lost to the ambient
     - W
   * - :math:`R`, :math:`R_1`, :math:`R_m`
     - thermal resistance between the fluid and the material; its two terms
       in the material
     - K/W
   * - :math:`r_i`, :math:`r_t`, :math:`r_a`, :math:`r_p`
     - inner and outer radii of the tube, outer radius of the coating, outer
       radius of the annulus of material
     - m
   * - :math:`T_i`, :math:`\bar T`, :math:`T_m`
     - temperature of mesh :math:`i`, mean of the meshes, melting temperature
     - K
   * - :math:`UA_{amb}`
     - heat transfer conductance between one module and the ambient
     - W/K
   * - :math:`\alpha`
     - convective heat transfer coefficient inside the tubes
     - W/(m² K)
   * - :math:`\Delta h_{lat}`
     - latent heat of the phase-change material
     - J/kg
   * - :math:`\Delta t`
     - time step
     - s
   * - :math:`\lambda_t`, :math:`\lambda_{Al}`, :math:`\lambda_{eq}`
     - thermal conductivities of the tube, of aluminium, of the equivalent
       material
     - W/(m K)
   * - :math:`\rho_s`, :math:`\rho_l`
     - densities of the phase-change material as a solid and as a liquid
     - kg/m³
   * - :math:`Nu`, :math:`Re`, :math:`Pr`, :math:`f`
     - Nusselt, Reynolds and Prandtl numbers, friction factor, in the tubes
     - –
   * - :math:`c_p`, :math:`\lambda_f`, :math:`\mu`, :math:`\mu_w`
     - specific heat capacity, thermal conductivity and viscosity of the fluid;
       viscosity at the wall temperature :math:`T_w`
     - SI
   * - :math:`C_{sh,i}`, :math:`X`
     - heat capacity of the shell per mesh, rise of :math:`\bar T` over a step
       (``shell_capacity="mean"``)
     - J/K, K
   * - :math:`T_{amb}`, :math:`T_{target}`
     - ambient temperature, target temperature of the fluid at the outlet
     - K
   * - :math:`Q_{design}`, :math:`m_{th}`, :math:`N_{th}`, :math:`N`, :math:`k`
     - energy to store, mass of equivalent material of one module, estimated
       and tested numbers of modules, aspect factor of the sizing
     - J, kg, –


Assumptions and range of validity
---------------------------------

- All branches of the store behave alike, and one of them represents the
  store.
- In each mesh, the material, the lattice and, by default, the shell share
  one temperature; heat flows radially from the fluid through the resistance
  :math:`R`, and no heat is conducted along the tubes from mesh to mesh.
- The latent heat is spread over about 12 K around the melting temperature,
  and the material keeps a constant density, the mean of its solid and liquid
  densities.
- The tubes and the aluminium coating store no heat; their masses
  (``m_tube_box``, ``m_coating_box``) are informative only.
- The fluid has no heat capacity of its own in the balance and no pressure
  drop, so its outlet pressure equals its inlet pressure.
- The losses to the ambient depend on the mean temperature of the store only.
- The explicit time integration holds for time steps short compared with the
  time a mesh takes to change temperature appreciably.

The enthalpy table spans :math:`T_m \pm 175` K; outside this range, the
interpolation returns the temperature at the end of the table. The default
geometry and masses describe the CEA module (16 tubes of 17.2 mm outer
diameter and 1 m length, 304 kg of erythritol, 108.9 kg of lattice and 180 kg
of shell per module); another module needs its own values. The code
attributes these masses to Table 5 of the SEHRENE deliverable D4.7, but the
version of this deliverable published on Zenodo
:footcite:p:`champel2025sehrened47` reviews methods to measure the state of
charge of a store, and its Table 5 does not contain them.


Inputs, parameters and outputs
------------------------------

``TES_simulation.set_parameters`` passes its arguments to ``TES_step``, which
rejects any name that is not one of its attributes.

.. list-table::
   :header-rows: 1
   :widths: 24 56 20

   * - Name
     - Meaning
     - Unit
   * - **Inputs** (``TES_step.set_inputs``)
     -
     -
   * - ``fluid``
     - heat transfer fluid, by its CoolProp name
     - –
   * - ``h_su``, ``P_su``
     - inlet specific enthalpy and pressure of the fluid
     - J/kg, Pa
   * - ``m_dot``
     - flow rate entering the store, :math:`\dot m`
     - kg/s
   * - ``T_amb``
     - ambient temperature, :math:`T_{amb}`, only if ``UA_amb`` > 0
     - K
   * - **Parameters**
     -
     -
   * - ``T_PCM``
     - melting temperature, :math:`T_m`
     - K
   * - ``cp_sol``, ``cp_liq``
     - :math:`c_s`, :math:`c_l`
     - J/(kg K)
   * - ``Dh_latent``
     - latent heat, :math:`\Delta h_{lat}`
     - J/kg
   * - ``rho_PCM_sol``, ``rho_PCM_liq``
     - :math:`\rho_s`, :math:`\rho_l`
     - kg/m³
   * - ``lambda_eq``
     - :math:`\lambda_{eq}`
     - W/(m K)
   * - ``n_segment_box``, ``n_pass_box``
     - :math:`n_{seg}`, :math:`n_{pass}`
     - –
   * - ``n_box_serie``, ``n_box_parallel``
     - :math:`n_{ser}`, :math:`n_{par}`
     - –
   * - ``dt``
     - time step :math:`\Delta t`, set by ``simulate`` from its argument ``tau``
     - s
   * - ``UA_amb``
     - :math:`UA_{amb}` per module (default 0, no losses)
     - W/K
   * - ``shell_capacity``
     - ``"local"`` (default), ``"mean"`` or ``None``
     - –
   * - ``htc_correlation``
     - ``"Gnielinski"`` (default) or ``"Hausen"``
     - –
   * - ``n_subsegment_cell``
     - :math:`n_s` (default 5)
     - –
   * - ``De_tube``, ``thk_tube``, ``L_tube``, ``n_tubes_box``
     - outer diameter :math:`2 r_t`, wall thickness and length :math:`L_t` of
       the tubes, :math:`n_t` (defaults 17.2 mm, 2 mm, 1 m, 16)
     - m, –
   * - ``thk_alu``, ``thk_PCM``
     - thicknesses of the coating, :math:`r_a - r_t`, and of the annulus,
       :math:`r_p - r_a` (defaults 3 mm and 58.924 mm)
     - m
   * - ``lambda_tube``, ``lambda_alu``
     - :math:`\lambda_t`, :math:`\lambda_{Al}` (defaults 15 and 160)
     - W/(m K)
   * - ``rho_alu``, ``cp_alu``
     - density of aluminium, :math:`c_{Al}` (defaults 2698 kg/m³,
       930 J/(kg K))
     - SI
   * - ``V_PCM_box`` or ``m_PCM_box``
     - volume of material in one module (default 0.2227 m³, which holds
       304 kg of erythritol), or its mass, which then takes precedence
     - m³ or kg
   * - ``m_lattice_box``, ``m_shell_box``, ``cp_shell``
     - :math:`m_{lat}`, :math:`m_{shell}` and :math:`c_{sh}` (defaults
       108.9 kg, 180 kg, 500 J/(kg K))
     - kg, J/(kg K)
   * - **Outputs** of ``TES_step``
     -
     -
   * - ``ex``
     - outlet state of the fluid
     - SI
   * - ``Q.Q_dot``, ``Q_amb.Q_dot``
     - :math:`\dot Q` and :math:`\dot Q_{loss}` over the step
     - W
   * - ``T_PCM_new``, ``T_PCM_state``
     - temperatures of the meshes at the end of the step; after ``advance``,
       the current state
     - K
   * - ``T_HTF_nodes``
     - temperature of the fluid at the inlet of each mesh and at the outlet
       (:math:`N_x + 1` values)
     - K
   * - **Outputs** of ``simulate`` (a ``TES_lattice``)
     -
     -
   * - ``time``
     - times of the steps, from 0
     - s
   * - ``T_PCM_eq``, ``T_HTF``
     - temperatures of the meshes and of the fluid, one row per time
     - K
   * - ``T_HTF_ex``, ``T_HTF_mix_out``
     - outlet temperature of the store; after mixing with the bypass
     - K
   * - ``Q_dot_tot``, ``Q_dot_loss_tot``
     - :math:`\dot Q` and :math:`\dot Q_{loss}` at each step
     - W
   * - ``Q_tot``, ``Q_loss_tot``, ``Q_cum``, ``Q_loss_cum``
     - heat given by the fluid and heat lost, in total and cumulated over time
     - J

A ``TES_step`` is set with ``set_parameters`` and initialised with
``set_initial_state(T)``, with one temperature or one per mesh; then, at each
time step, it takes ``set_inputs``, ``solve`` and ``advance``. ``solve`` computes the
step without changing the state of the store, so that a cycle solver can call
it several times; ``advance`` accepts the new state. ``TES_lattice`` gives the
figures of a simulation with ``plot_all()`` and saves its results with
``save_results(folder, name)``.


Example
-------

The following example charges one module filled with erythritol, initially at
80 °C, with 700 kg/h of water at 135 °C and 5.5 bar for 9 h, with losses to an
ambient at 15 °C. The properties of erythritol and the conductance to the
ambient are those of the campaign ``"CEA_SoC_erythritol"`` of the example
script:

.. code-block:: python

   from labothappy.component.storage.TES_lattice import TES_simulation

   sim = TES_simulation()
   sim.set_parameters(T_PCM=118.7 + 273.15, cp_sol=1.72e3, cp_liq=2.74e3,
                      Dh_latent=321.5e3, rho_PCM_sol=1448.4, rho_PCM_liq=1281.5,
                      lambda_eq=9.55, n_segment_box=16, n_pass_box=4,
                      n_box_parallel=1, n_box_serie=1, UA_amb=5.4)
   history = sim.simulate(9*3600, 20, 700/3600, 135 + 273.15, 5.5e5, 80 + 273.15,
                          "water", T_amb=15 + 273.15)

   history.Q_tot / 3.6e6        # 44.3 kWh given by the water
   history.Q_loss_tot / 3.6e6   # 5.28 kWh lost to the ambient
   history.T_HTF_ex[-1]         # 407.37 K (134.2 °C) at the end
   history.plot_all()

The water gives 22.9 kW at the start, 7.8 kW after 1 h, and the store holds
39.0 kWh more at the end, which equals the heat given minus the heat lost. The
simulation takes about 15 s. The file
``labothappy/component/examples/storage/TES_lattice_example.py`` gives the
complete script, with other campaigns and the sizing. Its default campaign,
``"Yvernault_charge"``, compares the model with the measurements of
:footcite:t:`yvernault2026lattice`, which it loads from a module outside the
repository; it therefore runs only with ``exp_data`` given by the user or with
another campaign.


.. rubric:: References

.. footbibliography::


API
---

.. autoclass:: labothappy.component.storage.TES_lattice.TES_simulation
   :members: simulate, simulate_measured, TES_sizing

.. autoclass:: labothappy.component.storage.TES_lattice.TES_step
   :members: set_initial_state, solve, advance

.. autoclass:: labothappy.component.storage.TES_lattice.TES_lattice
   :members: record_initial_state, record_step, plot_all, save_results, load_results, Q_final_comparison
