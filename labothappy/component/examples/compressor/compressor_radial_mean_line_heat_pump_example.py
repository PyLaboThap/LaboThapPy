"""
Radial compressors of heat pumps with the mean-line model: CO2 and organic fluids, vaneless diffuser, with a map.

    solve_type = "rows" : impeller and diffuser solved (modes M_N and P_N)
    solve_type = "map"  : the compressor is read on its map (modes M_N, P_N and P_M)

Cases:
  "Meroni_Pentane", "Meroni_Isopentane", "Meroni_Cyclopentane", "Meroni_R1233zdE" :
        steam-generation heat pump, evaporation 100 C, condensation 153 C. Meroni A, PhD thesis DTU 2018, Table 4.5
        (geometry, p. 104), Table 4.1 (thickness, clearances, roughness, p. 87) and Table 4.3 (cycle, p. 95).
        Results of another model, not measurements. Pentane: p01 printed 59.27 bar, 5.927 bar used (saturation at
        100 C: 5.93 bar). His fifth fluid, MM, is not possible: no viscosity in CoolProp.
  "Schiffmann_R134a" : small domestic heat pump compressor, MEASURED: total pressure ratio 2.35, eta_tt 0.800
        (Meroni, Tables 4.4 and C.1).
  "Jiang_CO2" : first stage of a CO2 heat pump compressor, Jiang P. et al., Scientific Reports 14 (2024) 5286,
        doi 10.1038/s41598-024-55698-y, Tables 1-3. Pressure ratio 1.6 (design value of the Compal software).
        NOT published, assumed here: blade angles, blade thickness, axial length, roughness, b3, splitter length.
Surge is not predicted by the model.
The map is saved in the folder compressor_map next to this file. It is generated when map_generation = True, or when
the file does not exist yet (generate it again after a change of the geometry).
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from labothappy.component.compressor.compressor_radial_mean_line import CompressorRadialMeanLine
from labothappy.toolbox.turbomachinery.mean_line_radial_compressor_mapping import compressor_map_plot

if __name__ == "__main__":

    solve_type     = "map"    # "rows" or "map"
    case_study     = "Meroni_R1233zdE"    # see the list above
    mode           = "P_N"    # "M_N" (P_ex computed), "P_N" (m_dot computed) or "P_M" (N_rot computed, map only)
    map_generation = False    # True: compute the map again (else the saved file is used)
    map_plots      = True     # figures of the map

    # -------------------------------------------------------------------------
    # Geometry and operating point (all the variables are given, each mode uses the ones it needs)
    # -------------------------------------------------------------------------
    # Meroni, Table 4.5. T01 [K], p01 [bar], m_dot [kg/s], N [rpm], radii, widths and L_z [mm], blade angles [deg]
    # (beta1b: at the mean radius), total pressure ratio and eta_tt of his model.
    # P_ex [bar]: static exit pressure of our model at his mass flow (in his design the condensation pressure at 153 C
    # is the TOTAL exit pressure)
    meroni_columns = ("fluid", "T01", "p01", "m_dot", "N", "r1s", "r1h", "b2", "L_z", "beta2b", "beta1b", "Z", "r3",
                      "PR", "eta_tt", "P_ex")
    meroni_designs = {
        "Meroni_Pentane":
            ("n-Pentane", 391.2, 5.927, 5.73, 46000, 38.5, 12.7, 7.9, 36.0, 43.6, 45.1, 19, 73.5, 2.828, 0.892, 13.22),
        "Meroni_Isopentane":
            ("Isopentane", 390.4, 7.22, 7.45, 43985, 38.4, 10.5, 9.9, 39.1, 44.8, 47.7, 19, 83.6, 2.721, 0.851, 17.36),
        "Meroni_Cyclopentane":
            ("Cyclopentane", 387.1, 4.16, 3.88, 48000, 38.4, 13.1, 9.3, 35.3, 44.7, 49.7, 20, 73.8, 2.965, 0.886, 9.84),
        "Meroni_R1233zdE":
            ("R1233zd(E)", 376.2, 10.42, 7.85, 28802, 29.1, 9.4, 5.8, 27.6, 43.1, 34.5, 19, 73.8, 2.765, 0.907, 22.16),
    }

    if case_study in meroni_designs:
        design = dict(zip(meroni_columns, meroni_designs[case_study]))
        fluid     = design["fluid"]
        P_su_op   = design["p01"]*1e5                               # Pa (total)
        T_su_op   = design["T01"]                                   # K (total)
        m_dot_op  = design["m_dot"]                                 # kg/s
        N_rot_op  = design["N"]                                     # RPM
        P_ex_op   = design["P_ex"]*1e5                              # Pa (static)
        reference = (design["PR"], design["eta_tt"])

        # Blade angle at the hub and at the shroud: tan(beta) proportional to the radius
        r1s, r1h = design["r1s"]*1e-3, design["r1h"]*1e-3           # m
        r1_mean  = np.sqrt((r1s**2 + r1h**2)/2)                     # m
        tan_mean = np.tan(np.radians(design["beta1b"]))
        geometry = dict(
            r1s     = r1s,
            r1h     = r1h,
            r2      = 0.055,                            # m
            b2      = design["b2"]*1e-3,                # m
            L_z     = design["L_z"]*1e-3,               # m
            Z_full  = design["Z"],
            beta1bs = np.arctan(tan_mean*r1s/r1_mean),  # rad
            beta1bh = np.arctan(tan_mean*r1h/r1_mean),  # rad
            beta2b  = np.radians(design["beta2b"]),     # rad
            t_b1    = 0.2*1e-3,                         # m
            t_b2    = 0.2*1e-3,                         # m
            eps_a   = 0.15*1e-3,                        # m
            eps_r   = 0.15*1e-3,                        # m
            eps_b   = 1*1e-3,                           # m
            k_s     = 0.002*1e-3,                       # m
            r3      = design["r3"]*1e-3,                # m
            b3      = design["b2"]*1e-3,                # m
        )

    elif case_study == "Schiffmann_R134a":
        fluid     = 'R134a'
        P_su_op   = 1.65*1e5       # Pa (total)
        T_su_op   = 265            # K (total)
        m_dot_op  = 0.039          # kg/s
        N_rot_op  = 180000         # RPM
        P_ex_op   = 3.4*1e5        # Pa (static), close to the result of the model at 0.039 kg/s
        reference = (2.35, 0.800)
        geometry = dict(
            r1s         = 5.6*1e-3,             # m
            r1h         = 2*1e-3,               # m
            r2          = 10*1e-3,              # m
            b2          = 1.2*1e-3,             # m
            L_z         = 7.693*1e-3,           # m
            Z_full      = 9,
            Z_splitter  = 9,
            LR_splitter = 0.5,
            beta1bs     = np.radians(56),       # rad
            beta1bh     = np.radians(30.23),    # rad
            beta2b      = np.radians(45),       # rad
            t_b1        = 0.1*1e-3,             # m
            t_b2        = 0.1*1e-3,             # m
            eps_a       = 0.15*1e-3,            # m
            eps_r       = 0.15*1e-3,            # m
            eps_b       = 1*1e-3,               # m
            k_s         = 0.01*1e-3,            # m
            r3          = 16.5*1e-3,            # m
            b3          = 0.9*1e-3,             # m
        )

    elif case_study == "Jiang_CO2":
        fluid     = 'CO2'
        reference = (1.6, None)
        P_su_op  = 49.5*1e5       # Pa (total)
        T_su_op  = 273.15 + 45    # K (total)
        m_dot_op = 6              # kg/s
        N_rot_op = 26000          # RPM
        P_ex_op  = 1.42*P_su_op   # Pa (static), close to the result of the model at 6 kg/s

        geometry = dict(
            r1h         = 0.013,            # m
            r1s         = 0.026,            # m
            r2          = 0.0665,           # m
            b2          = 3.93*1e-3,        # m
            Z_full      = 7,
            Z_splitter  = 7,
            eps_a       = 0.3*1e-3,         # m
            eps_r       = 0.3*1e-3,         # m
            eps_b       = 0.3*1e-3,         # m
            r3          = 0.08645,          # m
            # Assumed
            LR_splitter = 0.5,              # - : splitter length / full blade length
            beta1bs     = np.radians(63),   # rad : aligned with the flow at 6 kg/s
            beta1bh     = np.radians(44),   # rad : aligned with the flow at 6 kg/s
            beta2b      = np.radians(20),   # rad
            t_b1        = 1*1e-3,           # m
            t_b2        = 1*1e-3,           # m
            L_z         = 0.035,            # m
            k_s         = 0.01*1e-3,        # m
            b3          = 3.93*1e-3,        # m
        )

    else:
        raise ValueError(f"unknown case_study: {case_study}")

    Comp = CompressorRadialMeanLine()
    Comp.set_parameters(**geometry)
    Comp.set_inputs(
        fluid = fluid,
        P_su  = P_su_op,
        T_su  = T_su_op,
        m_dot = m_dot_op,
        N_rot = N_rot_op,
        P_ex  = P_ex_op,
    )

    # -------------------------------------------------------------------------
    # Map: 60 to 110 % of the speed at the inlet state of the inputs. For several inlet states, add
    # P_su_levels [Pa] and T_su_levels [K] (time multiplied by the number of states)
    # -------------------------------------------------------------------------
    if solve_type == "map":
        map_folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), "compressor_map")
        map_path = os.path.join(map_folder, f"radial_comp_map_{case_study}.parquet")
        if map_generation or not os.path.exists(map_path):
            print("Map generation (up to about 1 minute) ...")
            os.makedirs(map_folder, exist_ok=True)
            df_map = Comp.generate_map(N_grid=np.linspace(0.6, 1.1, 6)*N_rot_op, n_points=12)
            df_map.to_parquet(map_path)
        Comp.load_map(map_path)

    # -------------------------------------------------------------------------
    # Solve
    # -------------------------------------------------------------------------
    Comp.set_parameters(solve_type=solve_type, mode=mode)
    Comp.solve()
    print(f"{case_study}: {solve_type}, {mode}")
    Comp.print_results()
    print(f"  total pressure ratio {Comp.p0_ex_calc/P_su_op:.3f} | published at {m_dot_op} kg/s: total pressure ratio "
          f"{reference[0]}, eta_tt {reference[1]}")

    if solve_type == "map" and map_plots:
        df_map = pd.read_parquet(map_path)
        compressor_map_plot(df_map, operating_point=dict(m_dot=Comp.m_dot, P_su=Comp.su.p, P_ex=Comp.ex.p,
                                                         W_dot=Comp.W_dot))
        plt.show()
