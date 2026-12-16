import __init__

#%%

from connector.mass_connector import MassConnector
from connector.work_connector import WorkConnector
from connector.heat_connector import HeatConnector

from component.base_component import BaseComponent


import CoolProp.CoolProp as CP
import numpy as np
import math
import warnings

class TankIsothermal(BaseComponent):
    """
    Component: storage tank, one time step DT (fully mixed tank: one temperature).
    (Docstring rewritten 2026-12-10: it described a constant-pinch heat exchanger.)

    **Description**:
    
        Charge: a mass flow m_dot at (T_su, P_su) enters the tank during DT and mixes with the
        stored fluid. Discharge: a mass flow m_dot at (T_ex, P_ex) leaves the tank during DT.
        The filling rate FR, the stored state (sto_fluid) and the state of charge SOC are updated.

    **Assumptions**:

        - Fully mixed stored fluid; no pressure drop.
        - HeatLoss is a required parameter but is NOT used by the model (no loss to the ambient).

    **Connectors**:

        su (MassConnector): inlet (charge).
        ex (MassConnector): outlet (discharge).
        sto_fluid (MassConnector): stored fluid.
        Q_dot (HeatConnector): enthalpy flow of the entering (charge) or leaving (discharge) fluid
            m_dot*h [W] (absolute enthalpy: depends on the CoolProp reference state).

    **Parameters**:

        Vol: tank volume [m3]. HeatLoss: not used. DT: time step [s].

    **Inputs**:
        
        Charge: fluid, T_su [K], P_su [Pa], m_dot [kg/s].
        Discharge: fluid, T_ex [K], P_ex [Pa], m_dot [kg/s] (m_dot: mass flow rate LEAVING the tank).

    **Initial conditions** (set_initial_conditions): T_init [K], P_init [Pa], FR_init [-].

    **Fluids**: CoolProp HEOS names, or incompressible fluids 'INCOMP::Name'.
    """

    def __init__(self, fluid):
        super().__init__()
        self.su = MassConnector() # Working fluid supply
        self.ex = MassConnector()
        self.sto_fluid = MassConnector()
        self.Q_dot = HeatConnector()

        # CoolProp state. Incompressible fluid ('INCOMP::Name'): INCOMP backend with the short
        # name 'Name'; otherwise HEOS. The connectors keep the name as given.
        if fluid.startswith('INCOMP::'):
            self.AS = CP.AbstractState('INCOMP', fluid.split('::')[-1])
        else:
            self.AS = CP.AbstractState('HEOS', fluid)

        self.su.set_fluid(fluid)
        self.ex.set_fluid(fluid)
        self.sto_fluid.set_fluid(fluid)

        self.mode = 'Charge'
        self.FR = 0 # Filling Rate
        self.SOC = 0 # State of Charge

        self.init = {}
        self.initialized = False

    def get_required_inputs(self): # Used in check_calculablle to see if all of the required inputs are set
        # Return a list of required 
        
        if self.mode == 'Charge':
            return ['fluid', 'T_su', 'P_su', 'm_dot']

        elif self.mode == 'Discharge':
            return ['fluid', 'T_ex', 'P_ex', 'm_dot']
            
        else:
            raise ValueError("Mode is not 'Charge' nor 'Discharge'")
            
        return

    def get_required_parameters(self):
        return [
            'Vol', # Volume
            'HeatLoss', # Heat loss
            'DT' # Time interval in seconds
        ]

    def set_initial_conditions(self, T_init, P_init, FR_init):
        """Set the initial conditions for the thermocline."""
        
        # Get temperature at the triple point (freezing/melting point)
        self.sto_fluid.set_T(T_init)
        self.sto_fluid.set_p(P_init)            
        
        self.FR = FR_init
        self.SOC = self.FR
        
        self.init['P'] = P_init
        self.init['T'] = T_init
        self.init['FR'] = FR_init
        
        self.initialized = True
        
        return

    def set_mode(self, mode):
        """Set the initial conditions for the thermocline."""
        
        self.mode = mode
        return

    def system(self):
        
        if self.mode == 'Charge':
            self.AS.update(CP.PT_INPUTS, self.su.p, self.su.T)
            
            rho_in = self.AS.rhomass()
            Vdot_in = self.su.m_dot/rho_in
            vol_init = self.FR*self.params['Vol']
            vol_end = min(vol_init + Vdot_in*self.params['DT'], self.params['Vol'])
            self.FR = min(1, vol_end/self.params['Vol'])
            
            h_in = self.AS.hmass()
            self.AS.update(CP.PT_INPUTS, self.sto_fluid.p, self.sto_fluid.T)
            h_init = self.AS.hmass()
            rho_init = self.AS.rhomass()
            h_end = (vol_init*rho_init*h_init + h_in*self.su.m_dot*self.params['DT'])/(vol_init*rho_init + self.su.m_dot*self.params['DT'])
            # New stored state (p, h_end). The connector is reset first: setting h on its (T, p)
            # state gave the unsupported pair (T, h) for a moment (connector warning)
            p_sto = self.sto_fluid.p
            self.sto_fluid.reset()
            self.sto_fluid.set_p(p_sto)
            self.sto_fluid.set_h(h_end)
            self.Q_dot.set_Q_dot(h_in*self.su.m_dot)
        
        elif self.mode == 'Discharge':
            # Mass flow rate leaving the tank: the input 'm_dot' (stored on the su connector by
            # set_inputs). Before 2026-12-10 the model read self.ex.m_dot, never set (crash).
            m_dot_out = self.su.m_dot
            self.ex.set_m_dot(m_dot_out)
            
            self.AS.update(CP.PT_INPUTS, self.ex.p, self.ex.T)
            
            rho_out = self.AS.rhomass()
            # Volume flow rate leaving [m3/s] (before 2026-12-10: m_dot*rho instead of m_dot/rho)
            Vdot_out = m_dot_out/rho_out
            vol_init = self.FR*self.params['Vol']
            vol_end = vol_init - Vdot_out*self.params['DT']
            if vol_end < 0:
                warnings.warn(f"TankIsothermal: the tank is emptied during DT = {self.params['DT']} s "
                              f"(volume to discharge {Vdot_out*self.params['DT']:.4f} m3 > stored "
                              f"{vol_init:.4f} m3): FR set to 0.")
            # Filling rate cannot be negative (before 2026-12-10: min(0, ...), always <= 0)
            self.FR = max(0, vol_end/self.params['Vol'])
            
            h_out = self.AS.hmass()
            self.AS.update(CP.PT_INPUTS, self.sto_fluid.p, self.sto_fluid.T)
            h_init = self.AS.hmass()
            rho_init = self.AS.rhomass()
            # (self.ex.mdot -> m_dot_out: the connector attribute is m_dot)
            M_init = vol_init*rho_init               # stored mass at the start of DT [kg]
            M_out = m_dot_out*self.params['DT']      # mass leaving during DT [kg]
            if M_out < M_init:
                h_end = (M_init*h_init - M_out*h_out)/(M_init - M_out)
            else:
                h_end = h_init      # tank emptied (warning above): the last stored state is kept
            # New stored state (p, h_end). The connector is reset first: setting h on its (T, p)
            # state gave the unsupported pair (T, h) for a moment (connector warning)
            p_sto = self.sto_fluid.p
            self.sto_fluid.reset()
            self.sto_fluid.set_p(p_sto)
            self.sto_fluid.set_h(h_end)
            self.Q_dot.set_Q_dot(h_out*m_dot_out)
            
        else:
            raise ValueError("Mode is not 'Charge' nor 'Discharge'")
            
        # Highest temperature of the time step: inlet (charge) or outlet (discharge) temperature and
        # stored temperature (before 2026-12-10: su.T in both modes, None in discharge -> crash)
        if self.mode == 'Charge':
            T_flow = self.su.T
        else:
            T_flow = self.ex.T
        T_max = max(T_flow, self.sto_fluid.T)
        self.AS.update(CP.PT_INPUTS, self.sto_fluid.p, T_max)
        h_max = self.AS.hmass()
        rho_T_max = self.AS.rhomass()
        
        self.SOC = (self.sto_fluid.h*self.FR*self.params['Vol']*self.sto_fluid.D) / (h_max*self.params['Vol']*rho_T_max)
              
        return

    def solve(self):
        # Ensure all required checks are performed

        self.check_calculable()
        self.check_parametrized()

        if not self.calculable:
            print("IsothermalTank is not calculable, check inputs.")
            return
        
        if not self.parametrized:
            print("IsothermalTank is not parametrized, check parameters.")
            return

        if not self.initialized:
            print("IsothermalTank is not initialized, check initial conditions.")
            return   
        
        self.system()
        self.solved = True
        
        # self.update_connectors()
        return

    # def update_connectors(self):
        
    #     "Mass Connectors"

    #     self.sto_fluid.set_h(self.su.fluid)
    #     self.ex.set_T(self.T_ex)
    #     self.ex.set_p(self.P_sat)
    #     self.ex.set_m_dot(self.su.m_dot)
        
    #     "Heat conector"
    #     self.Q_dot.set_Q_dot(self.Q)

    def print_results(self):
        print("=== Heat Exchanger Results ===")
        print(f"Q: {self.Q_dot.Q_dot}")

        print(f"P_sat: {self.su.p}")

        print("======================")

    def print_states_connectors(self):
        print("=== Heat Exchanger States ===")
        print("Connectors:")
        print(f"  - su: fluid={self.su.fluid}, T={self.su.T}, p={self.su.p}, m_dot={self.su.m_dot}")
        print(f"  - ex: fluid={self.ex.fluid}, T={self.ex.T}, p={self.ex.p}, m_dot={self.ex.m_dot}")
        print(f"  - sto: fluid={self.sto_fluid.fluid}, T={self.sto_fluid.T}, p={self.sto_fluid.p}")
        print(f"  - Q_dot: {self.Q_dot.Q_dot}")
        print("======================")

# Test cases: run only when this file is executed (before 2026-12-10 they ran at import,
# so the module could not be imported)
if __name__ == "__main__":
    test = 'Discharge'

    if test == 'Charge':        
        tank = TankIsothermal('Water')
    
        tank.set_inputs(
            fluid = 'Water',
            T_su = 95 + 273.15,
            P_su = 10*1e5,
            m_dot = 1
            )
    
        tank.set_parameters(
            Vol = 3,
            DT = 60,
            HeatLoss = 0
            )
    
        tank.set_mode("Charge")
    
        tank.set_initial_conditions(95 + 273.15, 10*1e5, 0.5)
    
        tank.solve()

    elif test == 'Discharge':
        tank = TankIsothermal('Water')
    
        tank.set_inputs(
            fluid = 'Water',
            T_ex = 95 + 273.15,
            P_ex = 10*1e5,
            m_dot = 1
            )
    
        tank.set_parameters(
            Vol = 3,
            DT = 60,
            HeatLoss = 0
            )
    
        tank.set_mode("Discharge")
    
        tank.set_initial_conditions(95 + 273.15, 10*1e5, 0.5)
    
        tank.solve()

