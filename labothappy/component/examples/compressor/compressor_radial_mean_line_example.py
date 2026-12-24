"""
Example of the radial compressor mean-line model (impeller + vaneless diffuser): Eckardt impeller O.
Geometry and test conditions: Meroni A, PhD thesis DTU 2018, Table C.1 (p. 159); measured total-to-total
efficiency 0.886 at the design point, pressure ratio about 2 (Table 4.4).
Angles in rad from the meridional direction, given as magnitudes.
"""

import numpy as np

from labothappy.component.compressor.compressor_radial_mean_line import CompressorRadialMeanLine

if __name__ == "__main__":

    Comp = CompressorRadialMeanLine()

    Comp.set_inputs(
        fluid = 'Air',
        P_su  = 1.01325*1e5,   # Pa (total)
        T_su  = 288.15,        # K (total)
        N_rot = 14000,         # RPM
        m_dot = 5.32,          # kg/s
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

    Comp.solve()
    Comp.print_results()
