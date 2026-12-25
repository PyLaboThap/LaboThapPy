"""
Example of the radial compressor mean-line model (impeller + vaneless diffuser): Eckardt impeller O.
Geometry and test conditions: Meroni A, PhD thesis DTU 2018, Table C.1 (p. 159); measured total-to-total
efficiency 0.886 at the design point, pressure ratio about 2 (Table 4.4).
Angles in rad from the meridional direction, given as magnitudes.

    solve_type = "rows" : impeller and diffuser solved (modes M_N and P_N)
    solve_type = "map"  : the compressor is read on its map (modes M_N, P_N and P_M)
"""

import matplotlib.pyplot as plt
import numpy as np

from labothappy.component.compressor.compressor_radial_mean_line import CompressorRadialMeanLine
from labothappy.toolbox.turbomachinery.mean_line_radial_compressor_mapping import compressor_map_plot

if __name__ == "__main__":

    solve_type = "rows"    # "rows" or "map"
    mode       = "M_N"     # "M_N" (P_ex computed), "P_N" (m_dot computed) or "P_M" (N_rot computed, map only)
    map_plots  = True      # figures of the map (solve_type = "map")

    Comp = CompressorRadialMeanLine()

    Comp.set_inputs(
        fluid = 'Air',
        P_su  = 1.01325*1e5,   # Pa (total)
        T_su  = 288.15,        # K (total)
        N_rot = 14000,         # RPM
        m_dot = 5.32,          # kg/s (computed in mode P_N)
        P_ex  = 1.7709*1.01325*1e5,  # Pa (static, computed in mode M_N)
    )

    Comp.set_parameters(
        # Impeller
        r1s     = 0.14,            # m : inlet shroud radius
        r1h     = 0.045,           # m : inlet hub radius
        r2      = 0.2,             # m : exit radius
        b2      = 0.026,           # m : exit blade height
        L_z     = 0.13,            # m : axial length
        Z_full  = 20,              # - : full blades (no splitter blades)
        beta1bs = np.radians(63),  # rad : inlet blade angle at the shroud
        beta1bh = np.radians(32),  # rad : inlet blade angle at the hub
        beta2b  = np.radians(0),   # rad : exit blade angle (radial blades)
        t_b1    = 2.11*1e-3,       # m : blade thickness at the inlet
        t_b2    = 1.08*1e-3,       # m : blade thickness at the exit
        eps_a   = 0.372*1e-3,      # m : axial clearance
        eps_r   = 0.372*1e-3,      # m : radial clearance
        eps_b   = 0.372*1e-3,      # m : backface clearance
        k_s     = 0.002*1e-3,      # m : roughness

        # Vaneless diffuser
        r3 = 1.69*0.2,             # m : exit radius
        b3 = 0.51*0.026,           # m : exit width
    )

    Comp.set_parameters(solve_type=solve_type, mode=mode)

    if solve_type == "map":
        # Speed lines from 60 to 110 % of the speed. Several inlet states: P_su_levels [Pa], T_su_levels [K].
        # To keep the map: df_map.to_parquet(path), then Comp.load_map(path)
        df_map = Comp.generate_map(N_grid=np.linspace(0.6, 1.1, 11)*14000, n_points=15)

    Comp.solve()
    Comp.print_results()

    if solve_type == "map" and map_plots:
        compressor_map_plot(df_map, operating_point=dict(m_dot=Comp.m_dot, P_su=Comp.su.p, P_ex=Comp.ex.p,
                                                         W_dot=Comp.W_dot))
        plt.show()
