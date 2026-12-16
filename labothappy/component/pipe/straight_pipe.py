import math
import CoolProp.CoolProp as CP
import numpy as np

from labothappy.component.base_component import BaseComponent
from labothappy.connector.mass_connector import MassConnector

from labothappy.correlations.pressure_drop.friction.pipe_DP import pipe_DP
from labothappy.correlations.pressure_drop.momentum import pressure_drop_pipe_momentum
from labothappy.correlations.pressure_drop.gravity import gravity_pressure_drop
from labothappy.correlations.properties.two_phase import compute_two_phase_density, get_saturated_phase_properties
from labothappy.correlations.void_fraction.void_fraction import compute_void_fraction

PI = math.pi
EPS = 1e-12

# Correlation names of the former pressure_drop/pipe_DP.py -> names of friction/pipe_DP.py
OLD_CORRELATION_NAMES = {
    'Swamee-Jain': 'Swamee_Jain',
    'Cheng-CO2': 'Cheng_CO2',
    'friedel': 'Friedel',
    'Muller-Steinhagen & Heck': 'MSH',
}

# Outlet pressure iteration (the momentum and gravity terms depend on the outlet state)
MAX_ITERATIONS = 50
RELATIVE_TOLERANCE = 1e-9   # on dP, relative to the inlet pressure

class StraightPipe(BaseComponent):
    """
    **Component**: Straight Pipe

    **Model**:
        Adiabatic straight circular pipe, single-phase or two-phase flow.
        ΔP = ΔP_friction + ΔP_momentum + ΔP_gravity

    **Description**:
        Friction : friction/pipe_DP.py, evaluated at the inlet state over the full length L.
                   Single phase: Darcy-Weisbach with the chosen friction factor.
                   Two phase: chosen two-phase multiplier correlation (table 'EVAP' of pipe_DP,
                   used here for adiabatic flow).
        Momentum : pressure_drop_pipe_momentum (momentum.py), G² [M(h, p_out) - M(h, p_in)]:
                   acceleration caused by the pressure drop (flashing, gas expansion).
        Gravity  : gravity_pressure_drop (gravity.py), g ρ_m L sin(θ), in-situ density at the
                   mean pressure of the pipe.
        The momentum and gravity terms depend on p_out = p_in - ΔP: fixed-point iteration.

    **Assumptions**:
        - Adiabatic (no heat transfer): h_ex = h_su
        - Fully developed flow
        - Circular cross-section

    **Parameters**
    ----------
    D : float
        Pipe inner diameter [m]
    L : float
        Pipe length [m]
    K : float, optional
        Absolute surface roughness [m]. Default: 0 (smooth pipe)
    theta : float, optional
        Pipe inclination angle from horizontal [deg]. Default: 0 (horizontal).
        Positive = upward flow (pressure drop), negative = downward flow (pressure recovery).
    one_phase_correlation : str, optional
        'Churchill', 'Swamee_Jain', 'Haaland', 'Konakov', 'Petukhov' or 'Cheng_CO2'.
        Default: 'Churchill'
    two_phase_correlation : str, optional
        'Friedel', 'MSH', 'Lockhart_Martinelli', 'Homogeneous', 'Chisholm' or 'Gronnerud'.
        Default: 'Friedel'. ('Choi' is not available: it needs a quality change due to heat
        input, which an adiabatic pipe does not have.)
    void_fraction_model : str, optional
        See list of void fraction models. Used for the charge, the momentum and the gravity
        terms. Default: 'Zivi'

    **Inputs**
    ----------
    P_su : float
        Inlet pressure [Pa]
    h_su : float
        Inlet specific enthalpy [J/kg]
    m_dot : float
        Mass flow rate [kg/s]
    fluid : str
        Fluid name (e.g., 'Water', 'Air', 'R134a')

    **Outputs**
    ----------
    P_ex : float
        Outlet pressure [Pa]
    h_ex : float
        Outlet specific enthalpy [J/kg] (same as inlet, adiabatic)
    dP, dP_friction, dP_momentum, dP_gravity : float
        Total pressure drop and its three terms [Pa]
    """

    def __init__(self):
        super().__init__()
        self.su = MassConnector()  # Inlet
        self.ex = MassConnector()  # Outlet

    def get_required_inputs(self):
        return ['P_su', 'h_su', 'm_dot', 'fluid']

    def get_required_parameters(self):
        return ['D', 'L', 'K', 'theta']

    def solve(self):
        """
        Solve for outlet pressure and enthalpy.

        Detects single-phase vs two-phase and applies appropriate correlation.
        """
        self.check_calculable()
        self.check_parametrized()

        # ====================================================================
        # Get fluid properties at inlet
        # ====================================================================
        # CoolProp state: same backend as the inlet connector. Incompressible fluid
        # ('INCOMP::Name'): INCOMP backend with the short name 'Name'; otherwise HEOS.
        if self.su.AS.backend_name() == 'IncompressibleBackend':
            self.AS = CP.AbstractState('INCOMP', self.su.fluid.split('::')[-1])
        else:
            self.AS = CP.AbstractState('HEOS', self.su.fluid)
        self.AS.update(CP.HmassP_INPUTS, self.su.h, self.su.p)

        # Check if two-phase
        x = self.AS.Q()  # Returns quality if two-phase, else -1 (-inf for an incompressible fluid)

        if x > EPS and x < 1.0 - EPS:
            # ================================================================
            # TWO-PHASE FLOW
            # ================================================================
            self._solve_two_phase(x)
        else:
            # ================================================================
            # SINGLE-PHASE FLOW
            # ================================================================
            self._solve_single_phase()

        self.solved = True

    def _solve_single_phase(self):
        """Solve single-phase pressure drop."""
        rho_su = self.AS.rhomass()
        mu_su = self.AS.viscosity()
        A_cross = PI * self.params['D']**2 / 4  # Cross-sectional area [m²]

        one_phase_correlation = self.params.get('one_phase_correlation', 'Churchill')  # Default to Churchill correlation
        G = self.su.m_dot/A_cross

        # Inlet state for the friction correlation (single phase: mu and rho are needed)
        cond = {'G': G, 'p': self.su.p, 'h': self.su.h, 'mu': mu_su, 'rho': rho_su}
        self.dP = self._pressure_drop(G, cond, 'SP', one_phase_correlation)

        self.ex.set_fluid(self.su.fluid)
        self.ex.set_m_dot(self.su.m_dot)
        self.ex.set_h(self.su.h)
        self.ex.set_p(self.su.p - self.dP)

        self.rho_ex = self.ex.D

        # Charge inventory using mean density
        rho_mean = (rho_su + self.rho_ex) / 2.0
        self.charge = A_cross * self.params['L'] * rho_mean

        self.velocity = self.su.m_dot / (rho_su * A_cross)
        self.quality = None


    def _solve_two_phase(self, x):
        """Solve two-phase pressure drop (friction + momentum + gravity)."""
        A_cross = PI * self.params['D']**2 / 4  # Cross-sectional area [m²]

        props = get_saturated_phase_properties(self.AS)
        rho_l = props["rho_l"]
        rho_v = props["rho_v"]

        # Compute void fraction and mass inventory at the inlet state, before
        # the pressure drop functions move self.AS to other states.
        void_fraction_model = self.params.get('void_fraction_model', 'Zivi')  # Default to Zivi model
        alpha = compute_void_fraction(self.AS, self.params, self.su.m_dot, void_fraction_model=void_fraction_model)
        rho_tp = compute_two_phase_density(x, rho_l, rho_v, alpha)
        self.charge = rho_tp * self.params['L'] * (PI * self.params['D']**2 / 4)

        two_phase_correlation = self.params.get('two_phase_correlation', 'Friedel')
        G = self.su.m_dot/A_cross

        # Inlet state for the friction correlation (two phase: p and x are needed)
        cond = {'G': G, 'p': self.su.p, 'h': self.su.h, 'x': x}
        self.dP = self._pressure_drop(G, cond, 'EVAP', two_phase_correlation)

        self.ex.set_fluid(self.su.fluid)
        self.ex.set_m_dot(self.su.m_dot)
        self.ex.set_h(self.su.h)
        self.ex.set_p(self.su.p - self.dP)

        self.quality = x
        self.void_fraction = alpha


    def _pressure_drop(self, G, cond, flow_state, correlation):
        """
        Total pressure drop of the pipe [Pa] = friction + momentum + gravity.

        G : mass flux [kg/m²s]. cond : inlet state for pipe_DP (see friction/pipe_DP_correlation_bank).
        flow_state : 'SP' or 'EVAP' (table of pipe_DP). correlation : name in that table
        (names of the former pressure_drop/pipe_DP.py are accepted, see OLD_CORRELATION_NAMES).
        Stores self.dP_friction, self.dP_momentum, self.dP_gravity.
        """
        # Former correlation names (e.g. 'Swamee-Jain') -> current names (e.g. 'Swamee_Jain')
        correlation = OLD_CORRELATION_NAMES.get(correlation, correlation)
        if correlation == 'Choi':
            raise ValueError("StraightPipe: the 'Choi' correlation needs a quality change due to heat "
                             "input; an adiabatic pipe has none. Use e.g. 'Friedel' or 'MSH'.")

        p_su = self.su.p
        h = self.su.h
        void_fraction_model = self.params.get('void_fraction_model', 'Zivi')

        # Geometry in the names of friction/pipe_DP (inner diameter D_t_i)
        geom = {'D_t_i': self.params['D'],
                'L': self.params['L'],
                'K': self.params.get('K', 0.0),
                'gamma': self.params.get('theta', 0.0)}

        # Elevation change of the pipe [m] (> 0 upward)
        theta_rad = math.radians(self.params.get('theta', 0.0))
        dz = self.params['L'] * math.sin(theta_rad)

        # 1. Friction at the inlet state, over the full length L
        dP_friction = pipe_DP(self.AS, geom, cond, flow_state, {flow_state: correlation})

        # 2. Momentum and gravity depend on the outlet pressure: fixed-point iteration on p_out
        dP_momentum = 0.0
        dP_gravity = 0.0
        dP = dP_friction
        for iteration in range(MAX_ITERATIONS):
            p_ex = p_su - dP
            p_mean = 0.5 * (p_su + p_ex)

            # Momentum: inlet at (h, p_su), outlet at (h, p_ex)
            dP_momentum = pressure_drop_pipe_momentum(self.AS, G, h, h, p_su, void_fraction_model,
                                                      self.params, p_out=p_ex)

            # Gravity: in-situ density at the mean pressure
            dP_gravity = gravity_pressure_drop(self.AS, h, h, p_mean, dz, void_fraction_model,
                                               self.params, G)

            dP_new = dP_friction + dP_momentum + dP_gravity
            converged = abs(dP_new - dP) < RELATIVE_TOLERANCE * p_su
            dP = dP_new
            if converged:
                break

        self.dP_friction = dP_friction
        self.dP_momentum = dP_momentum
        self.dP_gravity = dP_gravity
        return dP


    def print_results(self):
        """Print summary of straight pipe analysis."""
        print("=" * 60)
        print("STRAIGHT PIPE RESULTS")
        print("=" * 60)
        print(f"Diameter D        : {self.params['D']*1e3:.2f} mm")
        print(f"Length L          : {self.params['L']:.2f} m")

        if self.quality is None:
            # Single-phase
            print(f"\nSINGLE-PHASE FLOW")
            print(f"Velocity          : {self.velocity:.2f} m/s")
            print(f"Mass inventory    : {self.charge:.4f} kg")
        else:
            # Two-phase
            print(f"\nTWO-PHASE FLOW")
            print(f"Quality x         : {self.quality:.4f}")
            print(f"Void fraction α   : {self.void_fraction:.4f}")
            print(f"Mass inventory    : {self.charge:.4f} kg")

        print(f"Pressure drop ΔP  : {self.dP:.2f} Pa")
        print(f"  friction        : {self.dP_friction:.2f} Pa")
        print(f"  momentum        : {self.dP_momentum:.2f} Pa")
        print(f"  gravity         : {self.dP_gravity:.2f} Pa")
        print("=" * 60)
