# -*- coding: utf-8 -*-
"""
Example of the radial turbine off-design model (RadialTurbineMeanLine), with an optional map,
same organisation as axial_ML_turbine_example.py.

    solve_type = "rows" : the blade rows are solved (modes M_N and P_N)
    solve_type = "map"  : the turbine is read on the map (modes M_N, P_N and P_M)

The geometry comes from the sizing model (RadialTurbineMeanLineDesign.export_params_dict).
The map is saved in the folder turbine_map next to this file. It is generated when
map_generation = True, or when the file does not exist yet (generate it again after a change of the geometry).
"""

import os

import matplotlib.pyplot as plt
import numpy as np

from labothappy.toolbox.turbomachinery.mean_line_axial_turbine_mapping import map_plot_speed, plot_power_eta_vs_mdot
from labothappy.component.expander.radial_ML_turbine import RadialTurbineMeanLine
from labothappy.sizing.turbomachinery.turbine.radial.radial_ML_design import RadialTurbineMeanLineDesign

if __name__ == "__main__":

    solve_type     = "map"     # "map" or "rows"
    map_mode       = "P_N"     # "M_N", "P_N" or "P_M" ("P_M" needs the map)
    case_study     = "TCO2_Aqel"
    map_generation = False     # True: compute the map again (else the saved file is used)
    map_plots      = True      # figures of the map

    # Map at several inlet states: n levels between -range and +range around P_su, T_su of the inputs.
    # inlet_map = False: map at the inlet state of the inputs only.
    inlet_map  = True
    P_su_range = 0.20          # [-] of P_su
    T_su_range = 0.20          # [-] of T_su in deg C
    n_P_su     = 3             # number of P_su levels
    n_T_su     = 5             # number of T_su levels
    N_range    = (0.6, 1.2)    # [-] speeds of the map, times N_rot_op
    n_N        = 9             # number of speed lines of each map
    n_points   = 15            # mass flows per speed line (closer to each other near choking)

    # -------------------------------------------------------------------------
    # Geometry: designed by the sizing model (Aqel 2023 mean line) at the design point, then exported
    # -------------------------------------------------------------------------
    if case_study == "TCO2_Aqel":
        Turb_design = RadialTurbineMeanLineDesign('CO2')
        Turb_design.set_inputs(
            mdot  = 100,             # kg/s
            W_dot = 4.69*1e6,        # W : first guess of the power only
            p0_su = 140*1e5,         # Pa (total)
            T0_su = 273.15 + 121,    # K (total)
            p_ex  = 39.8*1e5,        # Pa (static)
        )
        Turb_design.set_parameters(
            S_b4_ratio = 1.05,       # [-]
            t_TE_S     = 5*1e-4,     # [m]
            cl_a       = 0.4*1e-3,   # [m] : axial clearance
            cl_r       = 0.4*1e-3,   # [m] : radial clearance
            damping    = 0.5,        # [-]
            r5t_guess  = 0.15,       # [m]
            r4_guess   = 0.22,       # [m]
        )
        # Design variables psi = Dh0/u4^2, phi = vm5/u4, xhi = vm5/vm4, r5/r4, r5h/r5t (within Aqel 2023, Table 6.5).
        # Turb_design.design(...) would optimise them (PSO, several minutes).
        Turb_design.design_point(0.9, 0.23, 1.0, 0.58, 0.6)
        turb_params = Turb_design.export_params_dict()
        print(f"[design] W_dot = {Turb_design.W_dot/1e6:.3f} MW | eta_is = {Turb_design.eta_is:.4f} | "
              f"N_rot = {turb_params['N_rot_rated']:.1f} RPM | r4 = {turb_params['r4']*1e3:.1f} mm")

    # -------------------------------------------------------------------------
    # Operating point (here the design point): set all of them so that any mode finds what it needs
    # -------------------------------------------------------------------------
    m_dot_op = turb_params['mdot_rated']     # kg/s
    N_rot_op = turb_params['N_rot_rated']    # RPM
    P_su_op  = turb_params['p0_su']          # Pa (total)
    T_su_op  = turb_params['T0_su']          # K (total)
    P_ex_op  = turb_params['p_ex']           # Pa (static)

    #%%
    Turb_OD = RadialTurbineMeanLine('CO2')

    Turb_OD.set_inputs(
        m_dot = m_dot_op,
        P_su  = P_su_op,
        T_su  = T_su_op,
        P_ex  = P_ex_op,
        N_rot = N_rot_op,
        fluid = 'CO2',
    )

    # Geometry of the design (blades, radii, widths, angles, clearances; A_volute and volute_Ks with the
    # geometry model RadialTurbineGeometryDesign, else no volute loss)
    Turb_OD.set_parameters(**turb_params)

    #%%
    # Map file: folder turbine_map next to this example (created if missing), one file per case study
    MAP_FOLDER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "turbine_map")
    os.makedirs(MAP_FOLDER, exist_ok=True)
    MAP_SAVE_PATH = os.path.join(MAP_FOLDER, f"radial_turb_map_{case_study}{'_inlet' if inlet_map else ''}.parquet")

    # -------------------------------------------------------------------------
    # Map generation (optional; also when the file does not exist yet)
    # -------------------------------------------------------------------------
    if map_generation or not os.path.exists(MAP_SAVE_PATH):
        P_su_levels = None       # None: inlet state of the inputs only
        T_su_levels = None
        if inlet_map:
            T_su_op_C   = T_su_op - 273.15
            P_su_levels = P_su_op*np.linspace(1 - P_su_range, 1 + P_su_range, n_P_su)
            T_su_levels = T_su_op_C*np.linspace(1 - T_su_range, 1 + T_su_range, n_T_su) + 273.15

        print(f"Map generation: {n_P_su if inlet_map else 1} x {n_T_su if inlet_map else 1} inlet states, "
              f"{n_N} speeds, {n_points} mass flows per speed ...")
        df_map = Turb_OD.generate_map(
            N_grid      = np.linspace(N_range[0], N_range[1], n_N)*N_rot_op,   # RPM
            P_su_levels = P_su_levels,                                          # Pa
            T_su_levels = T_su_levels,                                          # K
            n_points    = n_points,
        )
        df_map.to_parquet(MAP_SAVE_PATH)
        print(f"[map] {len(df_map)} points saved in {MAP_SAVE_PATH}")

    Turb_OD.load_map(MAP_SAVE_PATH)
    print(Turb_OD.map_interpolator)

    # -------------------------------------------------------------------------
    # Figures of the map (optional): inlet level closest to the inputs
    # -------------------------------------------------------------------------
    if map_plots:
        import pandas as pd

        df_map = pd.read_parquet(MAP_SAVE_PATH)

        P_levels = df_map["P_su"].unique()
        T_levels = df_map["T_su"].unique()
        P_plot   = P_levels[np.argmin(np.abs(P_levels - P_su_op))]
        T_plot   = T_levels[np.argmin(np.abs(T_levels - T_su_op))]
        df_level = df_map[(df_map["P_su"] == P_plot) & (df_map["T_su"] == T_plot)].reset_index(drop=True)
        print(f"Figures at P_su = {P_plot/1e5:.1f} bar, T_su = {T_plot - 273.15:.1f} C")

        design_point = dict(P_su=P_su_op, P_ex=P_ex_op, N_rot=N_rot_op, m_dot=m_dot_op)
        map_plot_speed(df_level, design_point=design_point)
        plt.show()

        plot_power_eta_vs_mdot(df_level)
        plt.show()

    #%%
    # -------------------------------------------------------------------------
    # Solve
    # -------------------------------------------------------------------------
    def print_results(case):
        print(f"{case:12s}: m_dot = {Turb_OD.ex.m_dot:7.2f} kg/s | N_rot = {Turb_OD.W.N_rot:8.1f} RPM | "
              f"P_ex = {Turb_OD.ex.p/1e5:6.2f} bar | W_dot = {Turb_OD.W_dot/1e6:6.3f} MW | "
              f"eta_is = {Turb_OD.eta_is:.4f}")
        if Turb_OD.map_outside or Turb_OD.flow_limit:
            print(f"              outside the map: {Turb_OD.map_outside}, "
                  f"flow limit: {Turb_OD.flow_limit or 'none'} ({Turb_OD.choked_row})")

    if solve_type == "rows" and map_mode == "P_M":
        raise ValueError("map_mode 'P_M' (N_rot computed) needs solve_type = 'map'")

    Turb_OD.set_parameters(solve_type=solve_type, mode=map_mode)

    if map_mode == "M_N":
        Turb_OD.set_inputs(m_dot=m_dot_op, N_rot=N_rot_op)
    elif map_mode == "P_N":
        Turb_OD.set_inputs(P_ex=P_ex_op, N_rot=N_rot_op)
    elif map_mode == "P_M":
        Turb_OD.set_inputs(m_dot=m_dot_op, P_ex=P_ex_op)

    Turb_OD.solve()
    print_results(f"{solve_type}, {map_mode}")

    # Same point solved row by row, to see the error of the map (P_M: at the speed found on the map)
    if solve_type == "map":
        Turb_OD.set_parameters(solve_type="rows", mode="M_N")
        Turb_OD.set_inputs(m_dot=Turb_OD.inputs['m_dot'], N_rot=Turb_OD.inputs['N_rot'])
        Turb_OD.solve()
        print_results("rows, M_N")
