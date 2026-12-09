# -*- coding: utf-8 -*-
"""
Created on Tue Jul 30 14:32:39 2024

@author: Basile
"""

from labothappy.component.base_component import BaseComponent

# In-channel single-phase HTC: pipe correlations on the hydraulic diameter (former gnielinski_pipe_htc)
from labothappy.correlations.convection.pipe_HTC import pipe_HTC
# Pressure drop of each side (2026-12-09): friction of the equivalent channel (pipe correlations), momentum,
# gravity, optional ports
from labothappy.correlations.pressure_drop.friction.pipe_DP import pipe_DP
from labothappy.correlations.pressure_drop.momentum import pressure_drop_pipe_momentum
from labothappy.correlations.pressure_drop.gravity import gravity_pressure_drop
from labothappy.correlations.heat_exchanger.e_NTU import e_NTU

from labothappy.connector.mass_connector import MassConnector
from labothappy.connector.heat_connector import HeatConnector

import warnings

import numpy as np
import CoolProp.CoolProp as CP

class HexeNTU(BaseComponent):
    
    """
    **Component**: Heat Exchanger

    **Model**: ε-NTU (Effectiveness - Number of Transfer Units) method.

    **Description**:

        This component models a heat exchanger using the ε-NTU method, a widely used approach for estimating heat transfer performance 
        in steady-state conditions when outlet temperatures are not known a priori. It calculates heat transfer based on fluid properties, 
        flow configuration, and geometry using thermal resistances and heat transfer correlations.

        The model is applicable to various geometries (e.g., pipe-type, plate-type) and requires fluid and geometric properties. 
        The thermal effectiveness is computed via an external ε-NTU correlation, which supports multiple flow configurations 
        (e.g., CounterFlow, ParallelFlow, CrossFlow).

    **Assumptions**:

        - Steady-state operation.
        - No heat loss to the environment.
        - Pressure drop (2026-12-09): optional, per side (H_DP_ON / C_DP_ON, default False = no pressure
          drop as before). It does not change the heat transfer (properties at the inlet states).
        - Thermophysical properties are evaluated at average temperatures.
        - No phase change within the exchanger.

    **Connectors**:

        su_H (MassConnector): Hot fluid inlet connector.
        su_C (MassConnector): Cold fluid inlet connector.
        ex_H (MassConnector): Hot fluid outlet connector.
        ex_C (MassConnector): Cold fluid outlet connector.
        Q_hex (HeatConnector): Connector for total heat transfer rate.

    **Parameters**:
            
        Flow_Type : Flow configuration, names of correlations.heat_exchanger.e_NTU: 'CounterFlow',
                    'ParallelFlow', 'CrossFlow_Unmixed', 'CrossFlow_Mixed', 'ShellAndTube_1_2',
                    'ShellAndTube_n_passes' (+ parameter n_shell_pass) [-]
        (names of hex_MB / hex_geometry, 2026-12-02; former names in brackets)
        A_H, A_C: Heat transfer area of the hot / cold side [m²] (former A_htx, one area for both sides)
        L: Flow length of the channels [m] (former L_HTX)
        A_flow_H, A_flow_C: Flow cross-section of the hot / cold side [m²] (former A_canal_h, A_canal_c)
        Dh_H, Dh_C: Hydraulic diameter of the hot / cold channels [m] (former D_h, one value for both sides)
        k_wall: Thermal conductivity of the separating wall (plate) [W/m.K] (former k_plate)
        t_p: Thickness of the separating wall (plate) [m] (former t_plate)
        R_f: Fouling resistance [m².K/W], referred to A_H (former fouling)

        Optional (not used by the calculation, kept in params):
        V: Volume of the heat exchanger [m³] (former V_HTX)
        n_p: Number of plates [-] (former n_plates)
        Lambda: Corrugation pitch (wavelength) [m] (former co_pitch)
        beta: Chevron angle [rad] (former chevron_angle)
        HTC_correlation_H, HTC_correlation_C: single-phase in-channel correlation of each side
            (correlations.convection.pipe_HTC, table 'SP', on the hydraulic diameter Dh of the side and the
            length L). Default 'Gnielinski' (the former gnielinski_pipe_htc); None or 'auto' = automatic
            choice of pipe_HTC (select_pipe_HTC).

        Pressure drop (optional, 2026-12-09):
        H_DP_ON, C_DP_ON: compute the pressure drop of the side (default False: outlet pressure = inlet)
        DP_correlation_H, DP_correlation_C: friction correlation of the equivalent channel (pipe_DP names,
            single phase 'Churchill', 'Haaland', ...; two phase 'Friedel', 'MSH', ...); a name, a dict
            {'SP': ..., 'EVAP': ..., 'COND': ...} or None / 'auto' (default: automatic choice of pipe_DP)
        roughness: wall roughness of the channels [m] (default 0, smooth)
        dz_H, dz_C: elevation change of the side from its inlet to its outlet [m] (> 0 upward, default 0)
        K_port_H, K_port_C and D_port_H, D_port_C: sum of the local loss coefficients of the inlet + outlet
            ports [-] (velocity heads, user value) and port diameter [m]; both needed, otherwise no port loss

    **Pressure drop of a side** (when *_DP_ON): DP = friction + momentum + gravity + ports [Pa]
        friction : pipe_DP over the flow length L on the equivalent channel (diameter Dh of the side,
                   G = m_dot / A_flow of the side), state at the mean enthalpy of the side and the inlet
                   pressure (flow state SP, or COND (hot side) / EVAP (cold side) if this state is two-phase)
        momentum : G^2 (1/rho_out - 1/rho_in), homogeneous (pressure_drop_pipe_momentum)
        gravity  : g rho_m dz, rho_m averaged between inlet and outlet (gravity_pressure_drop)
        ports    : K_port G_port^2 / (2 rho_in), G_port = m_dot / (pi D_port^2 / 4)
        Results: DP_h, DP_c [Pa] and DP_detail = {'H': {'friction', 'momentum', 'gravity', 'ports'}, 'C': {...}}.

    **Heat transfer coefficients**: properties at the inlet state of each side (bulk), mass flux
        G = m_dot / A_flow of the side, no wall-viscosity correction (mu_w = mu).
        UA = 1 / (1/(h_H A_H) + 1/(h_C A_C) + t_p/(k_wall A_H) + R_f/A_H).

    **Inputs**:

        T_su_H: Hot fluid inlet temperature [K]
        P_su_H: Hot fluid inlet pressure [Pa]
        h_su_H: Hot fluid inlet enthalpy [J/kg]
        fluid_H: Hot fluid identifier [-]
        m_dot_H: Hot fluid mass flow rate [kg/s]

        T_su_C: Cold fluid inlet temperature [K]
        P_su_C: Cold fluid inlet pressure [Pa]
        h_su_C: Cold fluid inlet enthalpy [J/kg]
        fluid_C: Cold fluid identifier [-]
        m_dot_C: Cold fluid mass flow rate [kg/s]

    **Outputs**:

        h_ex_H: Hot fluid outlet enthalpy [J/kg]
        P_ex_H: Hot fluid outlet pressure [Pa]
        h_ex_C: Cold fluid outlet enthalpy [J/kg]
        p_ex_C: Cold fluid outlet pressure [Pa]
        Q_dot: Heat transfer rate [W]
"""
    
    
    def __init__(self):
        super().__init__()
        self.su_H = MassConnector()
        self.su_C = MassConnector()

        self.ex_H = MassConnector()
        self.ex_C = MassConnector() # Mass_connector

        self.Q_hex = HeatConnector()

    def get_required_inputs(self):
        # Return a list of required inputs
        return ['P_su_H', 'T_su_H', 'm_dot_H', 'fluid_H', 'P_su_C', 'T_su_C', 'm_dot_C', 'fluid_C']

    def get_required_parameters(self):
        """ Returns the list of required parameters to describe the geometry and physical configuration """
        return ['A_H', 'A_C', 'L', 'Flow_Type',
                'A_flow_H', 'A_flow_C', 'Dh_H', 'Dh_C',
                'k_wall', 't_p', 'R_f']
    
    def solve(self):
        self.check_calculable()
        self.check_parametrized()
        
        # CoolProp states: same backend as the inlet connector. Incompressible fluid ('INCOMP::Name'):
        # INCOMP backend with the short name 'Name'; otherwise HEOS.
        self.incomp_H = False
        self.incomp_C = False
        if self.calculable:
            self.incomp_H = self.su_H.AS.backend_name() == 'IncompressibleBackend'
            self.incomp_C = self.su_C.AS.backend_name() == 'IncompressibleBackend'
        if self.incomp_H:
            self.AS_H = CP.AbstractState('INCOMP', self.su_H.fluid.split('::')[-1])
        else:
            self.AS_H = CP.AbstractState('HEOS', self.su_H.fluid)
        if self.incomp_C:
            self.AS_C = CP.AbstractState('INCOMP', self.su_C.fluid.split('::')[-1])
        else:
            self.AS_C = CP.AbstractState('HEOS', self.su_C.fluid)
        
        
        if self.calculable and self.parametrized:
            
            # Detect Phase change
            # self.detect_phase_change()
            
            # Calcul de C_r
            # cp_h = PropsSI('C', 'H', self.su_hot.h, 'P', self.su_hot.p, self.su_hot.fluid)
            # cp_c = PropsSI('C', 'H', self.su_cold.h, 'P', self.su_cold.p, self.su_cold.fluid)
            
            self.AS_H.update(CP.HmassP_INPUTS, self.su_H.h, self.su_H.p)
            cp_h = self.AS_H.cpmass()

            self.AS_C.update(CP.HmassP_INPUTS, self.su_C.h, self.su_C.p)
            cp_c = self.AS_C.cpmass()

            
            
            C_h = cp_h*self.su_H.m_dot #Heat capacity rate
            C_c = cp_c*self.su_C.m_dot
            
            C_min = min(C_h, C_c)
            C_max = max(C_h, C_c)
            C_r = C_min/C_max # Heat capacity ratio
                        
            # Calcul de NTU
            T_w = (self.su_H.T + self.su_C.T)/2
            
            # --- Heat transfer coefficient estimation using Gnielinski correlation ---
            # mu_h, Pr_h, k_h = PropsSI(('V','PRANDTL','L'), 'H', self.su_hot.h, 'P', self.su_hot.p, self.su_hot.fluid)
            # mu_c, Pr_c, k_c = PropsSI(('V','PRANDTL','L'), 'H', self.su_cold.h, 'P', self.su_cold.p, self.su_cold.fluid)
            
            self.AS_H.update(CP.HmassP_INPUTS, self.su_H.h, self.su_H.p)
            mu_h = self.AS_H.viscosity()
            Pr_h = self.AS_H.Prandtl()
            k_h = self.AS_H.conductivity()
            
            self.AS_C.update(CP.HmassP_INPUTS, self.su_C.h, self.su_C.p)
            mu_c = self.AS_C.viscosity()
            Pr_c = self.AS_C.Prandtl()
            k_c = self.AS_C.conductivity()


            
            G_h = self.su_H.m_dot/self.params['A_flow_H']
            G_c = self.su_C.m_dot/self.params['A_flow_C']
                        
            # Channel of each side = equivalent tube of diameter Dh of the side and length L
            geom_channel_H = {'D_t_i': self.params['Dh_H'], 'Dh': self.params['Dh_H'],
                              'L_t': self.params['L'], 'L': self.params['L']}
            geom_channel_C = {'D_t_i': self.params['Dh_C'], 'Dh': self.params['Dh_C'],
                              'L_t': self.params['L'], 'L': self.params['L']}

            # (the former call passed Pr in the place of the wall viscosity mu_w: Sieder-Tate factor
            #  (mu/Pr)^0.14 instead of 1; here mu_w = mu, no wall correction)
            choice_h = self.params.get('HTC_correlation_H', 'Gnielinski')
            cond_h = {'G': G_h, 'mu': mu_h, 'Pr': Pr_h, 'k': k_h, 'T_w': T_w, 'heating': False}
            self.AS_H.update(CP.HmassP_INPUTS, self.su_H.h, self.su_H.p)
            h_h = pipe_HTC(self.AS_H, geom_channel_H, cond_h, 'SP', {'SP': choice_h})

            choice_c = self.params.get('HTC_correlation_C', 'Gnielinski')
            cond_c = {'G': G_c, 'mu': mu_c, 'Pr': Pr_c, 'k': k_c, 'T_w': T_w, 'heating': True}
            self.AS_C.update(CP.HmassP_INPUTS, self.su_C.h, self.su_C.p)
            h_c = pipe_HTC(self.AS_C, geom_channel_C, cond_c, 'SP', {'SP': choice_c})

            self.h_h = h_h
            self.h_c = h_c

            AU = (1/(self.params['A_H']*h_h) + 1/(self.params['A_C']*h_c) + self.params['t_p']/(self.params['k_wall']*self.params['A_H']) + self.params['R_f']/self.params['A_H'])**(-1)         

            NTU = AU/C_min
                        
            # --- Calculate effectiveness from NTU correlation ---
            eps = e_NTU(NTU, C_r, self.params)

                        
            # --- Estimate maximum heat transfer Q(ideal case with infinite area) ---
            # h_c_Th = PropsSI('H','T',self.su_hot.T,'P',self.su_cold.p,self.su_cold.fluid)
            # h_h_Tc = PropsSI('H','T',self.su_cold.T,'P',self.su_hot.p,self.su_hot.fluid)
            
            # Enthalpy of each fluid at the inlet temperature of the other one. An incompressible fluid
            # is defined only on its temperature range (CoolProp INCOMP tables): outside it, the
            # enthalpy change is extrapolated with the inlet cp, with a warning.
            try:
                self.AS_C.update(CP.PT_INPUTS, self.su_C.p, self.su_H.T)
                h_c_Th = self.AS_C.hmass()
            except ValueError:
                if not self.incomp_C:
                    raise
                warnings.warn(f"hex_eNTU: T_su_H = {self.su_H.T:.2f} K outside the range of the "
                              f"incompressible fluid {self.su_C.fluid}: h(T_su_H) extrapolated with cp.")
                h_c_Th = self.su_C.h + cp_c*(self.su_H.T - self.su_C.T)

            try:
                self.AS_H.update(CP.PT_INPUTS, self.su_H.p, self.su_C.T)
                h_h_Tc = self.AS_H.hmass()
            except ValueError:
                if not self.incomp_H:
                    raise
                warnings.warn(f"hex_eNTU: T_su_C = {self.su_C.T:.2f} K outside the range of the "
                              f"incompressible fluid {self.su_H.fluid}: h(T_su_C) extrapolated with cp.")
                h_h_Tc = self.su_H.h - cp_h*(self.su_H.T - self.su_C.T)

            
            
            # (the latent heats DH_pc_c / DH_pc_h computed here before were never used, and the
            #  saturation call failed for an incompressible cold fluid or a supercritical pressure)

            Qmax_c = self.su_C.m_dot*((h_c_Th - self.su_C.h))
            Qmax_h = self.su_H.m_dot*((self.su_H.h - h_h_Tc))
                        
            Qmax = min(Qmax_c, Qmax_h)
            
            Q = eps*Qmax  # Actual heat exchanged

            # --- Outlet enthalpies ---
            h_ex_H = self.su_H.h - Q/self.su_H.m_dot
            h_ex_C = self.su_C.h + Q/self.su_C.m_dot

            # --- Pressure drops (2026-12-09, optional: H_DP_ON / C_DP_ON) ---
            self.DP_detail = {}
            for side, AS, su, h_out, key in (('H', self.AS_H, self.su_H, h_ex_H, 'H_DP_ON'),
                                             ('C', self.AS_C, self.su_C, h_ex_C, 'C_DP_ON')):
                if self.params.get(key, False):
                    self.DP_detail[side] = self._side_pressure_drop(side, AS, su, h_out)
                else:
                    self.DP_detail[side] = {'friction': 0.0, 'momentum': 0.0, 'gravity': 0.0, 'ports': 0.0}
            self.DP_h = sum(self.DP_detail['H'].values())
            self.DP_c = sum(self.DP_detail['C'].values())

            # --- Set exhaust states (new enthalpies, pressures) and link to connectors ---
            self.ex_H.set_properties(H = h_ex_H, fluid = self.su_H.fluid, m_dot = self.su_H.m_dot, P = self.su_H.p - self.DP_h)
            self.ex_C.set_properties(H = h_ex_C, fluid = self.su_C.fluid, m_dot = self.su_C.m_dot, P = self.su_C.p - self.DP_c)

            self.Q_hex.set_Q_dot(Q)

            self.defined = True
        
        else:
            if not self.calculable:
                print("Input of the component not completely known. Required inputs:")
                for input in self.get_required_inputs():
                    if input not in self.inputs:
                        print(f"  - {input}")
                        
            if not self.parametrized:
                print("Parameters of the component not completely known. Required parameters:")
                for param in self.get_required_parameters():
                    if param not in self.params:
                        print(f"  - {param}")
    
    def _side_pressure_drop(self, side, AS, su, h_out):
        """Pressure drop terms of one side [Pa] (see the class docstring). side : 'H' or 'C'.
        AS : AbstractState of the side, su : inlet connector, h_out : outlet enthalpy [J/kg]."""
        p_in = su.p
        h_in = su.h
        A_flow = self.params['A_flow_' + side]
        Dh = self.params['Dh_' + side]
        G = su.m_dot / A_flow

        # Equivalent channel of the side (as for the heat transfer coefficient), with the roughness
        geom = {'D_t_i': Dh, 'Dh': Dh, 'L_t': self.params['L'], 'L': self.params['L'],
                'K': self.params.get('roughness', 0.0)}

        # Friction: state at the mean enthalpy of the side and the inlet pressure
        h_mean = 0.5 * (h_in + h_out)
        AS.update(CP.HmassP_INPUTS, h_mean, p_in)
        x_mean = -1.0
        if not getattr(self, 'incomp_' + side):
            try:
                x_mean = AS.Q()
            except ValueError:
                x_mean = -1.0
        if 0.0 < x_mean < 1.0:
            # two-phase mean state: condensation on the hot side, evaporation on the cold side
            if side == 'H':
                flow_state = 'COND'
            else:
                flow_state = 'EVAP'
            cond = {'G': G, 'm_dot': su.m_dot, 'p': p_in, 'x': x_mean}
        else:
            flow_state = 'SP'
            cond = {'G': G, 'm_dot': su.m_dot, 'p': p_in, 'mu': AS.viscosity(), 'rho': AS.rhomass()}
        choice = self.params.get('DP_correlation_' + side)
        if isinstance(choice, dict):
            choices = choice
        else:
            choices = {flow_state: choice}
        friction = pipe_DP(AS, geom, cond, flow_state, choices)

        # Momentum (acceleration) between the inlet and the outlet, homogeneous flow
        momentum = pressure_drop_pipe_momentum(AS, G, h_in, h_out, p_in, 'Homogeneous', geom)

        # Gravity: elevation change of the side from its inlet to its outlet
        dz = self.params.get('dz_' + side, 0.0)
        gravity = gravity_pressure_drop(AS, h_in, h_out, p_in, dz, 'Homogeneous', geom, G)

        # Ports: user loss coefficient (velocity heads) and port diameter
        K_port = self.params.get('K_port_' + side)
        D_port = self.params.get('D_port_' + side)
        ports = 0.0
        if K_port is not None and D_port is not None:
            AS.update(CP.HmassP_INPUTS, h_in, p_in)
            rho_in = AS.rhomass()
            G_port = su.m_dot / (np.pi * D_port**2 / 4)
            ports = K_port * G_port**2 / (2 * rho_in)
        elif K_port is not None or D_port is not None:
            warnings.warn(f"hex_eNTU: K_port_{side} and D_port_{side} are both needed for the port loss: "
                          "port loss set to 0.")

        return {'friction': float(friction), 'momentum': float(momentum), 'gravity': float(gravity),
                'ports': float(ports)}

    def print_results(self):
        if self.defined:
            print("=== Heat Exchanger Results ===")
            print(f"  - H_ex: fluid={self.ex_H.fluid}, T={self.ex_H.T}, p={self.ex_H.p}, m_dot={self.ex_H.m_dot}")
            print(f"  - C_ex: fluid={self.ex_C.fluid}, T={self.ex_C.T}, p={self.ex_C.p}, m_dot={self.ex_C.m_dot}")
            print(f"  - Q_dot: {self.Q_hex.Q_dot}")

        else:
            print("Heat Exchanger component is not defined. Ensure it is solved first.")