import warnings

import numpy as np
import CoolProp.CoolProp as CP

from labothappy.component.base_component import BaseComponent
from labothappy.connector.mass_connector import MassConnector


class LiquidReceiver(BaseComponent):
    """
    **Component**: Liquid Receiver

    **Model**: Liquid Receiver (charge-based level model)

    **Description**:

        This model determines the outlet specific enthalpy and outlet temperature of a
        liquid receiver. From the refrigerant charge held in the receiver, it computes
        the liquid filling ratio and the liquid level (height measured from the bottom
        of the internal volume).

        The receiver is a vertical cylindrical shell closed by two identical
        torispherical heads (crown radius R_crown, knuckle radius r_knuckle).

    **Assumptions**:
        - Steady-state operation.
        - The liquid receiver is well mixed; liquid and vapour are at saturation
          at the receiver pressure when both phases are present.
        - No heat losses to the environment.
        - No pressure difference due to the height of liquid: the pressure is
          uniform in the receiver.
        - h_ex = h_su and P_ex = P_su.

    **Connectors**:
        su (MassConnector): Mass connector for the supply side.

        ex (MassConnector): Mass connector for the exhaust side.

    **Parameters** (all internal dimensions, SI units):

        D_in: Internal diameter of the cylindrical shell [m]

        H_cyl: Height of the straight cylindrical part, including the straight
               flanges of the heads [m]

        R_crown: Internal crown (dish) radius of the heads [m]

        r_knuckle: Internal knuckle radius of the heads [m]

        D_dip_tube (optional, default 0): External diameter of the dip tube. Its volume is
               subtracted over the full height [m]

        V_dead (optional, default 0): Any additional internal volume to subtract
               (e.g. internals), spread uniformly over the height [m^3]

        x_tol (optional, default 1e-3): Tolerance on the inlet vapour quality used to
               decide that x_su = 0 [-]

    **Inputs**:

        fluid: Refrigerant name [-]

        h_su: Supply specific enthalpy [J/kg]

        P_su: Supply pressure [Pa]

        m_dot: Mass flow rate [kg/s]

        charge (optional): Refrigerant mass held in the receiver [kg].
               If given  -> "level" mode: the liquid level is computed from the charge.
               If absent -> "charge" mode: the charge is computed with eq. (3.90).

        level (optional): Liquid height from the bottom [m]. Only needed in "charge"
               mode with a saturated-liquid inlet (x_su = 0), where eq. (3.90)
               depends on the filling ratio.

        If neither charge nor level is given and the inlet is a saturated liquid, the
        charge cannot be determined: the receiver only passes the inlet state to the
        outlet ("pass_through" mode) and the charge and level outputs are None.

    **Outputs**:

        h_ex: Exhaust specific enthalpy [J/kg] (also in self.ex)

        T_ex: Exhaust temperature [K] (also in self.ex)

        L_LR: Liquid filling ratio, V_liq / V_LR, clipped to [0, 1] [-]

        L_LR_raw: Unclipped filling ratio (< 0: empty, > 1: overfilled) [-]

        level: Liquid height from the bottom of the internal volume [m]

        M_LR: Charge given by eq. (3.90) for the inlet state [kg]

        charge: Refrigerant charge in the receiver (imposed or computed) [kg]

        mode: "level" (charge imposed), "charge" (charge computed) or "pass_through"
              (charge and level unknown)

        level_status: "ok", "full", "empty" or "unknown" (pass_through mode)

        inlet_state: "subcooled", "saturated_liquid", "two_phase" or "superheated"
    """

    def __init__(self):
        super().__init__()
        self.su = MassConnector()
        self.ex = MassConnector()

        # Geometry tables (built once, rebuilt if the parameters change)
        self._geom_key = None
        self.z_grid = None   # height from the bottom [m]
        self.V_cum = None    # internal volume below z [m^3]
        self.V_LR = None     # total internal volume [m^3]
        self.H_LR = None     # total internal height [m]

        self.inlet_state = None
        self.mode = None
        self._reset_charge_results()

    def get_required_inputs(self):
        # "charge" (or "level" for a saturated-liquid inlet) are optional inputs
        return ["fluid", "h_su", "P_su", "m_dot"]

    def get_required_parameters(self):
        return ["D_in", "H_cyl", "R_crown", "r_knuckle"]

    def _reset_charge_results(self):
        """Charge and level outputs: None as long as they are not determined."""
        self.charge = None
        self.M_LR = None
        self.L_LR = None
        self.L_LR_raw = None
        self.V_liq = None
        self.level = None
        self.level_status = None

    # ------------------------------------------------------------------
    # Geometry
    # ------------------------------------------------------------------
    def _build_geometry(self, n_points=4001):
        """Tabulate the internal volume V(z) as a function of the height z
        measured from the bottom of the receiver."""
        D_in = self.params["D_in"]
        H_cyl = self.params["H_cyl"]
        R = self.params["R_crown"]
        r = self.params["r_knuckle"]
        D_tube = self.params.get("D_dip_tube", 0.0) or 0.0
        V_dead = self.params.get("V_dead", 0.0) or 0.0

        key = (D_in, H_cyl, R, r, D_tube, V_dead)
        if key == self._geom_key:
            return

        a = D_in / 2  # shell internal radius
        if not (0 < r < a <= R):
            raise ValueError("Geometry must satisfy 0 < r_knuckle < D_in/2 <= R_crown.")

        c = a - r  # radial distance of the knuckle centre from the axis
        z_c = np.sqrt((R - r) ** 2 - c ** 2)  # crown centre distance below the tangent line
        h_head = R - z_c  # head depth
        y_j = z_c * r / (R - r)  # knuckle/crown junction height above the tangent line

        def head_radius(y):
            """Internal radius at distance y from the tangent line into the head."""
            y = np.clip(y, 0.0, h_head)
            rad_knuckle = c + np.sqrt(np.maximum(r ** 2 - y ** 2, 0.0))
            rad_crown = np.sqrt(np.maximum(R ** 2 - (y + z_c) ** 2, 0.0))
            return np.where(y <= y_j, rad_knuckle, rad_crown)

        H_tot = 2 * h_head + H_cyl
        z = np.linspace(0.0, H_tot, n_points)

        radius = np.where(
            z < h_head,
            head_radius(h_head - z),                 # bottom head
            np.where(
                z <= h_head + H_cyl,
                a,                                   # cylindrical shell
                head_radius(z - h_head - H_cyl),     # top head
            ),
        )

        area = np.pi * radius ** 2
        area -= np.pi * D_tube ** 2 / 4              # dip tube
        area -= V_dead / H_tot                       # extra internals
        area = np.maximum(area, 0.0)

        # Cumulative volume (trapezoidal rule)
        V_cum = np.concatenate(([0.0], np.cumsum(0.5 * (area[1:] + area[:-1]) * np.diff(z))))

        self.z_grid = z
        self.V_cum = V_cum
        self.V_LR = V_cum[-1]
        self.H_LR = H_tot
        self.h_head = h_head
        self._geom_key = key

    def level_from_volume(self, V_liq):
        """Liquid height [m] for a given liquid volume [m^3]."""
        return float(np.interp(V_liq, self.V_cum, self.z_grid))

    def volume_from_level(self, level):
        """Liquid volume [m^3] for a given liquid height [m]."""
        return float(np.interp(level, self.z_grid, self.V_cum))

    # ------------------------------------------------------------------
    # Solve
    # ------------------------------------------------------------------
    def solve(self):
        # Perform checks to ensure the model can be calculated and has parameters
        self.check_calculable()
        self.check_parametrized()

        if not (self.calculable and self.parametrized):
            print("Liquid receiver model is either not calculable or not parametrized.")
            self.solved = False
            return

        try:
            fluid = self.inputs["fluid"]
            h_su = self.inputs["h_su"]
            P_su = self.inputs["P_su"]
            m_dot = self.inputs["m_dot"]
            M = self.inputs.get("charge")  # optional: None -> charge mode

            # Supply connector
            self.su.set_fluid(fluid)
            self.su.set_m_dot(m_dot)
            self.su.set_p(P_su)
            self.su.set_h(h_su)

            # Geometry
            self._build_geometry()
            V = self.V_LR

            # Saturation properties at the receiver pressure
            self.AS = CP.AbstractState("HEOS", fluid)
            self.AS.update(CP.PQ_INPUTS, P_su, 0.0)
            rho_l, h_l = self.AS.rhomass(), self.AS.hmass()
            self.AS.update(CP.PQ_INPUTS, P_su, 1.0)
            rho_v, h_v = self.AS.rhomass(), self.AS.hmass()

            self.AS.update(CP.HmassP_INPUTS, h_su, P_su)
            rho_su = self.AS.rhomass()

            # Inlet state classification (eq. 3.90)
            x_tol = self.params.get("x_tol", 1e-3)
            x_su = (h_su - h_l) / (h_v - h_l)
            if x_su < -x_tol:
                self.inlet_state = "subcooled"
            elif x_su <= x_tol:
                self.inlet_state = "saturated_liquid"
            elif x_su <= 1.0:
                self.inlet_state = "two_phase"
            else:
                self.inlet_state = "superheated"
            self.x_su = x_su

            self._reset_charge_results()
            if M is None and self.inputs.get("level") is None and self.inlet_state == "saturated_liquid":
                # ------- Pass-through mode: charge and level cannot be determined ----------
                self.mode = "pass_through"
                self.level_status = "unknown"
            elif M is None:
                # ---------------- Charge mode: compute M_LR from eq. (3.90) ----------------
                self.mode = "charge"
                self._solve_charge_mode(V, rho_l, rho_v, rho_su)
            else:
                # ---------------- Level mode: compute the level from the charge -------------
                self.mode = "level"
                if self.inputs.get("level") is not None:
                    warnings.warn("Both 'charge' and 'level' are given: 'level' is ignored.", RuntimeWarning)
                self._solve_level_mode(M, V, rho_l, rho_v, rho_su)

            # Exhaust: h_ex = h_su, P_ex = P_su
            self.ex.set_fluid(fluid)
            self.ex.set_m_dot(m_dot)
            self.ex.set_p(P_su)
            self.ex.set_h(h_su)

            self.defined = True
            self.solved = True

        except Exception as e:
            # Handle any errors that occur during solving
            self.solved = False
            print(f"Convergence problem in the liquid receiver model: {e}")

    # ------------------------------------------------------------------
    # Charge mode
    # ------------------------------------------------------------------
    def _solve_charge_mode(self, V, rho_l, rho_v, rho_su):
        """Charge computed from the inlet state with eq. (3.90).
        For a saturated-liquid inlet (x_su = 0) the level is given (see solve)."""
        if self.inlet_state == "subcooled":
            L = 1.0
            self.M_LR = V * rho_su
        elif self.inlet_state == "saturated_liquid":
            level_in = self.inputs["level"]
            if not 0.0 <= level_in <= self.H_LR:
                warnings.warn(
                    f"Imposed level {level_in * 1e3:.1f} mm is outside [0, {self.H_LR * 1e3:.1f}] mm: clipped.",
                    RuntimeWarning,
                )
            level_in = min(max(level_in, 0.0), self.H_LR)
            L = self.volume_from_level(level_in) / V
            self.M_LR = V * (L * rho_l + (1 - L) * rho_v)
        elif self.inlet_state == "two_phase":
            L = 0.0
            self.M_LR = V * rho_v
        else:  # superheated
            L = 0.0
            self.M_LR = V * rho_su

        self.L_LR = L
        self.L_LR_raw = L
        self.V_liq = L * V
        self.level = self.level_from_volume(self.V_liq)
        self.level_status = "full" if L >= 1.0 else ("empty" if L <= 0.0 else "ok")
        self.charge = self.M_LR

    # ------------------------------------------------------------------
    # Level mode
    # ------------------------------------------------------------------
    def _solve_level_mode(self, M, V, rho_l, rho_v, rho_su):
        """Liquid level computed from the imposed charge."""
        self.charge = M

        # Filling ratio from the charge: M = V * [L*rho_l + (1-L)*rho_v]
        L_raw = (M / V - rho_v) / (rho_l - rho_v)
        self.L_LR_raw = L_raw

        if L_raw > 1.0:
            self.level_status = "full"
            L = 1.0
            warnings.warn(
                f"Liquid receiver FULL of liquid: charge {M:.3f} kg exceeds the "
                f"saturated-liquid capacity {V * rho_l:.3f} kg (L_raw = {L_raw:.3f}). "
                "The receiver is flooded / the liquid is subcooled.",
                RuntimeWarning,
            )
        elif L_raw < 0.0:
            self.level_status = "empty"
            L = 0.0
            warnings.warn(
                f"Liquid receiver EMPTY of liquid: charge {M:.4f} kg is below the "
                f"saturated-vapour content {V * rho_v:.4f} kg (L_raw = {L_raw:.3f}).",
                RuntimeWarning,
            )
        else:
            self.level_status = "ok"
            L = L_raw

        self.L_LR = L
        self.level = self.level_from_volume(L * V)
        self.V_liq = L * V

        # Charge given by eq. (3.90) for the inlet state
        if self.inlet_state == "saturated_liquid":
            self.M_LR = V * (L * rho_l + (1 - L) * rho_v)
        elif self.inlet_state == "two_phase":
            self.M_LR = V * rho_v
        else:  # subcooled or superheated
            self.M_LR = V * rho_su

        # Consistency between the inlet state and the charge-based level
        if self.inlet_state == "subcooled" and self.level_status != "full":
            warnings.warn(
                "Inlet is subcooled (eq. 3.90 assumes a receiver full of liquid) "
                f"but the charge gives a partial level (L = {L:.3f}).",
                RuntimeWarning,
            )
        elif self.inlet_state in ("two_phase", "superheated") and self.level_status != "empty":
            warnings.warn(
                f"Inlet is {self.inlet_state} (eq. 3.90 assumes a receiver full of vapour) "
                f"but the charge gives a liquid level (L = {L:.3f}).",
                RuntimeWarning,
            )

    def print_results(self):
        print("=== Liquid receiver ===")
        print(f"Internal volume  : {self.V_LR * 1e3:.3f} L")
        print(f"Internal height  : {self.H_LR * 1e3:.1f} mm")
        print(f"Mode             : {self.mode}")
        print(f"Inlet state      : {self.inlet_state} (x_su = {self.x_su:.4f})")
        if self.mode == "pass_through":
            print("Charge and level : unknown (give 'charge' or 'level' to compute them)")
        else:
            print(f"Filling ratio    : {self.L_LR:.3f} (raw {self.L_LR_raw:.3f}) -> {self.level_status}")
            print(f"Liquid level     : {self.level * 1e3:.1f} mm")
            print(f"Charge           : {self.charge:.4f} kg")
            print(f"M_LR (eq. 3.90)  : {self.M_LR:.4f} kg")
        print(f"h_ex = {self.ex.h:.1f} J/kg, T_ex = {self.ex.T - 273.15:.2f} °C")


if __name__ == "__main__":
    # Geometry from the CAD drawing (external dimensions, 2.5 mm wall).
    # CHECK: whether 97 mm / R194 / R19.4 are external or internal dimensions,
    # and whether the 280 mm includes the 17.5 mm straight flanges of the heads.
    t = 2.5e-3
    LR = LiquidReceiver()
    LR.set_parameters(
        D_in=2 * 97e-3 - 2 * t,
        H_cyl=280e-3,
        R_crown=194e-3 - t,
        r_knuckle=19.4e-3 - t,
    )

    fluid = "R1233zd(E)"
    P = 5e5
    h_l = CP.PropsSI("H", "P", P, "Q", 0, fluid)

    # 1) Level mode: charge imposed -> liquid level
    LR.set_inputs(fluid=fluid, h_su=h_l, P_su=P, m_dot=0.1, charge=5.0)
    LR.solve()
    LR.print_results()

    # 2) Charge mode, subcooled inlet -> receiver full of liquid
    LR2 = LiquidReceiver()
    LR2.set_parameters(**LR.params)
    LR2.set_inputs(fluid=fluid, h_su=h_l - 10e3, P_su=P, m_dot=0.1)
    LR2.solve()
    LR2.print_results()

    # 3) Charge mode, saturated-liquid inlet -> level must be given
    LR3 = LiquidReceiver()
    LR3.set_parameters(**LR.params)
    LR3.set_inputs(fluid=fluid, h_su=h_l, P_su=P, m_dot=0.1, level=0.150)
    LR3.solve()
    LR3.print_results()