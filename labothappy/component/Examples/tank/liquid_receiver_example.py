# Geometry from the CAD drawing (external dimensions, 2.5 mm wall).
# CHECK: whether 97 mm / R194 / R19.4 are external or internal dimensions,
# and whether the 280 mm includes the 17.5 mm straight flanges of the heads.
from labothappy.component.tank.liquid_receiver import LiquidReceiver

import CoolProp.CoolProp as CP

# Geometry from the CAD drawing (external dimensions, 2.5 mm wall).
# CHECK: whether 97 mm / R194 / R19.4 are external or internal dimensions,
# and whether the 280 mm includes the 17.5 mm straight flanges of the heads.
t = 0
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