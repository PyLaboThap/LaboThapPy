from labothappy.component.base_component import BaseComponent
from labothappy.connector.mass_connector import MassConnector
from labothappy.correlations.void_fraction.void_fraction import compute_charge_density


class ValveIsenthalpic(BaseComponent):
    """
    **Component**: Valve

    **Model**: Isenthalpic

    **Descritpion**:

        This model determines the outlet conditions for an isenthalpic valve. This model can be used for on-design models of systems.

    **Assumptions**:

        - Steady-state operation.

    **Connectors**:

        su (MassConnector): Mass connector for the suction side.

        ex (MassConnector): Mass connector for the exhaust side.

    **Inputs**:

        P_su: Suction side pressure. [Pa]

        T_su: Suction side temperature. [K]

        P_ex: Exhaust side pressure. [Pa]

        fluid: Suction side fluid. [-]

    **Parameters**:

        V_int (optional): Internal volume of the valve. Only needed to compute the refrigerant charge. [m3]

        void_fraction_model (optional): Void fraction model used for the charge in two-phase, 'Zivi' by default. One of VOID_FRACTION_MODELS (correlations/void_fraction). [-]

        D (optional): Inner diameter. Only needed for the void fraction models that depend on the mass flux (NEEDS_FLOW), which also need m_dot. [m]

    **Ouputs**:

        h_ex: Exhaust side specific enthalpy. [J/kg] 

        T_ex: Exhaust side temperature. [K]

        charge: Refrigerant charge in the valve, based on the mean of the suction and exhaust densities. None if V_int is not given. [kg]
    """

    def __init__(self):
        super().__init__()
        self.su = MassConnector() # Mass_connector for the suction side
        self.ex = MassConnector() # Mass_connector for the exhaust side
        self.charge = None # Refrigerant charge [kg], only computed if V_int is given

    def get_required_inputs(self):
            # Return a list of required inputs
            return ['P_su', 'T_su', 'P_ex', 'fluid']

    def get_required_parameters(self):
        # V_int is optional: it is only used to compute the refrigerant charge
        return []

    def solve(self):
        # self.print_setup()
        self.charge = None
        self.check_calculable()
        self.check_parametrized()

        if not (self.calculable and self.parametrized):
            self.solved = False
            print("IsenthalpicValve could not be solved. It is not calculable and/or not parametrized")
            return
        try:
            
            h_ex = self.su.h
            self.update_connectors(h_ex)
            self._compute_charge()

            self.solved = True
        except Exception as e:
            print(f"Error: {e}")
            self.solved = False
            return
    
    def update_connectors(self, h_ex):
        
        self.ex.reset()
        
        self.ex.set_p(self.inputs['P_ex'])
        self.ex.set_h(h_ex)
        self.ex.set_fluid(self.su.fluid)
        self.ex.set_m_dot(self.su.m_dot)

    def _compute_charge(self):
        V_int = self.params.get('V_int')
        if V_int is None:
            return

        void_fraction_model = self.params.get('void_fraction_model') or 'Zivi'
        rho_su = compute_charge_density(self.su, self.params, void_fraction_model)
        rho_ex = compute_charge_density(self.ex, self.params, void_fraction_model)

        rho_mean = 0.5 * (rho_su + rho_ex)
        self.charge = rho_mean * V_int

    def print_results(self):
        print("=== Expansion Valve Results ===")
        print("Connectors:")
        print(f"  - su: fluid={self.su.fluid}, T={self.su.T}, p={self.su.p}, m_dot={self.su.m_dot}")
        print(f"  - ex: fluid={self.ex.fluid}, T={self.ex.T}, p={self.ex.p}, m_dot={self.ex.m_dot}")

        print("\nResults:")
        print(f"  - h_ex: {self.ex.h}")
        print(f"  - T_ex: {self.ex.T}")
        if self.charge is not None:
            print(f"  - charge: {self.charge} [kg]")
        print("=========================")

    def print_states_connectors(self):
        print("Mass connectors:")
        print(f"  - su: fluid={self.su.fluid}, T={self.su.T} [K], p={self.su.p} [Pa], h={self.su.h} [J/kg], s={self.su.s} [J/K.kg], m_dot={self.su.m_dot} [kg/s]")
        print(f"  - ex: fluid={self.ex.fluid}, T={self.ex.T} [K], p={self.ex.p} [Pa], h={self.ex.h} [J/kg], s={self.ex.s} [J/K.kg], m_dot={self.ex.m_dot} [kg/s]")
        print("=========================")

