# -*- coding: utf-8 -*-
"""
Created on Mon Apr 20 16:43:31 2026

@author: Basile
"""

import numpy as np
from CoolProp.CoolProp import PropsSI
from scipy.optimize import fsolve, minimize
import matplotlib.pyplot as plt

from labothappy.machine.circuit_fpi import CircuitFPI
from labothappy.connector.mass_connector import MassConnector
from labothappy.component.expander.turbine_mean_line_Aungier import AxialTurbineMeanLine
from labothappy.component.heat_exchanger.hex_MB import HexMB
from labothappy.component.pump.pump_curve_similarity import PumpCurveSimilarity

import os
os.environ["NUMEXPR_MAX_THREADS"] = "1"    # no threading inside workers
os.environ["OMP_NUM_THREADS"]     = "1"    # same for OpenMP (numpy, scipy)
os.environ["MKL_NUM_THREADS"]     = "1"    # same for MKL
os.environ["OPENBLAS_NUM_THREADS"]= "1"    # same for OpenBLAS

def CO2_OD_TC(mdot_CO2_guess, P_high, SC_target, N_pp, N_exp, mute_print=1):
    # -------- 1) Instanciate Circuit --------
    fluid = 'CO2'
    CO2_TC = CircuitFPI(fluid)
    
    if mute_print:
        CO2_TC.mute_print()
    
    # -------- 2) Create components --------
    Turbine = AxialTurbineMeanLine(fluid)
    GasHeater = HexMB('STHE')
    Recuperator = HexMB('PCHE')
    Pump = PumpCurveSimilarity()
    Condenser = HexMB('STHE')
    
    # -------- 3) Set component parameters --------
    # 3.1) Turbine
    
    Turb_params = {'type': 'Axial Turbine',
        'mdot_rated': 318.437021666738,
        'Wdot_rated': 15244151.612636594,
        'N_rot_rated': 2864.775003723627,
        'total_to_static_efficiency': 0.8851473369105862,
        'DP_rated': 2.93,
        'n_stages': 7,
        'p0_su': 15309670.5,
        'T0_su': 406.4,
        'p_ex': 5220928,
        'r_m': 0.20956432565203412,
        'delta_tip': 0.0004,
        'N_lw': 0,
        'D_lw': 0,
        'e_blade': 2e-06,
        'stator': {'h_blade_S': [0.024581131784973807,
          0.02731115991390685,
          0.030535241526643685,
          0.0343428949996286,
          0.03884110173212556,
          0.04415656370209263,
          0.05044235012970171,
          0.05396446226956401],
          'chord_S': [0.017387241421509592,
          0.018189646227485024,
          0.019157515021682635,
          0.020309513815586707,
          0.021666371275761282,
          0.023250883041521515,
          0.025089330758218745,
          0.026110623182803244],
          'xhi_S1': [-0.5493774236565352,
          -0.5493774236565352,
          -0.5493774236565352,
          -0.5493774236565352,
          -0.5493774236565352,
          -0.5493774236565352,
          -0.5493774236565352,
          -0.5493774236565352],
          'xhi_S2': [1.1268112059950612,
          1.1268112059950612,
          1.1268112059950612,
          1.1268112059950612,
          1.1268112059950612,
          1.1268112059950612,
          1.1268112059950612,
          1.1268112059950612],
          'pitch_S': [0.014118294382457852,
          0.014769840363216227,
          0.015555741716329778,
          0.01649115508675976,
          0.01759291197811346,
          0.01887952225855718,
          0.020372326403956538,
          0.021201607297417914],
          'o_S': [0.00407007938170583,
          0.004257909709554279,
          0.00448447255112079,
          0.004754137325719167,
          0.005071756287732223,
          0.0054426655373106475,
          0.005873017193716411,
          0.006112085665777279],
          't_TE_S': [0.0005, 0.0005, 0.0005, 0.0005, 0.0005, 0.0005, 0.0005, 0.0005],
          't_blade_S': [0.0017387241421509593,
          0.0018189646227485025,
          0.0019157515021682636,
          0.002030951381558671,
          0.0021666371275761284,
          0.0023250883041521517,
          0.0025089330758218745,
          0.0026110623182803248],
          'n_blade_S': [93, 89, 85, 80, 75, 70, 65, 62],
          'R_c_S': [0.02593658923532629,
          0.02713353838605762,
          0.02857731056016104,
          0.03029574989120514,
          0.03231977738022937,
          0.034683397336424615,
          0.03742581415244761,
          0.03894927848261039]},
        'rotor': {'h_blade_R': [0.02599623192810525,
          0.028975662485097392,
          0.03249353115560146,
          0.03664835013019067,
          0.041556335411602884,
          0.04735747516384924,
          0.054218932168004906,
          None],
          'chord_R': [0.017804442744401783,
          0.018691926981905842,
          0.019754111574023726,
          0.0210108023910845,
          0.02248355410347207,
          0.02419698360942641,
          0.02617885482072475,
          None],
          'xhi_R1': [0.5033968740474793,
          0.5033968740474793,
          0.5033968740474793,
          0.5033968740474793,
          0.5033968740474793,
          0.5033968740474793,
          0.5033968740474793,
          None],
          'xhi_R2': [-1.1544956444218015,
          -1.1544956444218015,
          -1.1544956444218015,
          -1.1544956444218015,
          -1.1544956444218015,
          -1.1544956444218015,
          -1.1544956444218015,
          None],
          'pitch_R': [0.015148494029818542,
          0.015903589253319174,
          0.01680732419089942,
          0.017876550204477332,
          0.01912960658162921,
          0.02058743803494024,
          0.022273666839919944,
          None],
          'o_R': [0.004776675516045738,
          0.005014774752793548,
          0.005299743578132708,
          0.005636895621769747,
          0.006032013691274512,
          0.006491702145839364,
          0.007023409643056108,
          None],
          't_TE_R': [0.0005, 0.0005, 0.0005, 0.0005, 0.0005, 0.0005, 0.0005, None],
          't_blade_R': [0.0019275069515591894,
          0.0020395300073626607,
          0.002174650407702253,
          0.0022904090712424882,
          0.0024358345376652743,
          0.002590844225248941,
          0.002758858045024202,
          None],
          'n_blade_R': [87, 83, 78, 74, 69, 64, 59, None],
          'R_c_R': [0.02655892943743007,
          0.02788279177780649,
          0.029467255051191132,
          0.03134186372129275,
          0.03353877094100647,
          0.036094697795777626,
          0.03905105977860335,
          None]}}
    
    Turbine.set_parameters(
        r_m = Turb_params['r_m'],
        nStages = Turb_params['n_stages'],
        mdot_rated = Turb_params['mdot_rated'],
        DP_rated = Turb_params['DP_rated'],
        damping = 0.3,
        delta_tip = Turb_params['delta_tip'],
        N_lw = Turb_params['N_lw'],
        D_lw = Turb_params['D_lw'],
        e_blade = Turb_params['e_blade'],
        solve_type = 'map',
        map_mode = "P_N",
        )
           
    Turbine.set_stage_parameters(
        h_blade_S = Turb_params['stator']["h_blade_S"],
        chord_S = Turb_params['stator']["chord_S"],
        xhi_S1 = Turb_params['stator']["xhi_S1"],
        xhi_S2 = Turb_params['stator']["xhi_S2"],
        pitch_S = Turb_params['stator']["pitch_S"], 
        o_S = Turb_params['stator']["o_S"], 
        t_TE_S = Turb_params['stator']["t_TE_S"], 
        t_blade_S = Turb_params['stator']["t_blade_S"], 
        n_blade_S = Turb_params['stator']["n_blade_S"], 
        R_c_S = Turb_params['stator']["R_c_S"], 
        
        h_blade_R = Turb_params['rotor']["h_blade_R"],
        chord_R = Turb_params['rotor']["chord_R"],
        xhi_R1 = Turb_params['rotor']["xhi_R1"],
        xhi_R2 = Turb_params['rotor']["xhi_R2"],
        pitch_R = Turb_params['rotor']["pitch_R"],
        o_R = Turb_params['rotor']["o_R"],
        t_TE_R = Turb_params['rotor']["t_TE_R"],
        t_blade_R = Turb_params['rotor']["t_blade_R"],
        n_blade_R = Turb_params['rotor']["n_blade_R"],
        R_c_R = Turb_params['rotor']["R_c_R"],
        )

    # Turbine map of the repository (same file as the former absolute path on Basile's Desktop, checked
    # 2026-12-09): component/examples/expander/turbine_map, relative to this file
    MAP_SAVE_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..",
                                 "component", "examples", "expander", "turbine_map",
                                 "turb_map_TCO2_ORC.parquet")
    Turbine.load_map_df(MAP_SAVE_PATH)

    # 3.2) GasHeater
    "Geometry Loading"
    # Parameter names of hex_MB (2026-12-09, renaming of 2026-11-25): Baffle_cut -> BC, Shell_ID -> D_s,
    # Tube_L -> L_t, Tube_OD -> D_t_o, Tube_t -> t_t, central_spacing -> B, Tube_pass -> n_passes,
    # n_tubes -> n_t, pitch_ratio -> PR, tube_cond -> k_wall, tube_layout -> theta (same angle, deg),
    # foul_s -> R_f_S, foul_t -> R_f_T, Shell_Side -> shell_side
    params_GH = {'n_series': 1,
              'n_parallel': 3,
              'R_f_T': 0.000176,
              'R_f_S': 0.000176,
              'k_wall': 20,
              'shell_side': 'H',
              'Flow_Type': 'Shell&Tube',
              'n_disc': 20,
              'D_s': 1.8288,
              'L_t': 5.832,
              'D_t_o': 0.009525,
              't_t': 0.0005588,
              'B': 0.37,
              'n_passes': 1,
              'n_t': 16164,
              'PR': 1.33,
              'theta': 0,
              'BC': 34.973}
    
    GasHeater.set_parameters(**params_GH)
    
    # Correlation names of the dispatchers (2026-12-09): Shell_Kern_HTC / _DP -> 'Kern' (shell side),
    # Gnielinski_DP -> 'Petukhov' (Gnielinski's friction factor), Choi_DP -> 'Choi',
    # Flow_boiling -> None (automatic choice; the CO2 of the gas heater is transcritical anyway)
    GH_H_Corr = {"SC" : "Kern", "1P" : "Kern", "2P" : "Kern"}
    GH_C_Corr = {"SC" : "Gnielinski", "1P" : "Gnielinski", "2P" : None}
    
    GH_H_DP = {"SC" : "Kern", "1P" : "Kern", "2P" : "Kern"}
    GH_C_DP = {"SC" : "Petukhov", "1P" : "Petukhov", "2P" : "Choi"}
    
    GasHeater.set_htc(htc_type="Correlation", Corr_H=GH_H_Corr, Corr_C=GH_C_Corr) # 'User-Defined' or 'Correlation'
    GasHeater.set_DP(DP_type="Correlation_Disc", Corr_C=GH_C_DP, Corr_H=GH_H_DP)
    
    # 3.3) Condenser
    # same renaming as the gas heater ('cross_passes' removed: not a parameter of hex_MB)
    params_CD = {"n_series": 1,
                "n_parallel": 10,
                "R_f_T": 0.000176,
                "R_f_S": 0.000176,
                "k_wall": 20,
                "shell_side": "C",
                'Flow_Type': 'Shell&Tube',
                'n_disc': 20,
                "D_s": 1.6764,
                "L_t": 6.8,
                "D_t_o": 0.0254,
                "t_t": 0.0012446,
                "B": 1.7,
                "n_passes": 1,
                "n_t": 2106,
                "PR": 1.25,
                "theta": 0,
                "BC": 18.0,
              }
    
    Condenser.set_parameters(**params_CD)
    
    # Thome_Condensation -> 'Thome' (pipe condensation), Shell_Kern_HTC / _DP -> 'Kern',
    # Gnielinski_DP -> 'Petukhov', Choi_DP -> 'Choi'
    CD_H_Corr = {"SC" : "Gnielinski", "1P" : "Gnielinski", "2P" : "Thome"}
    CD_C_Corr = {"SC" : "Kern", "1P" : "Kern", "2P" : "Kern"}
    
    CD_H_DP = {"SC" : "Petukhov", "1P" : "Petukhov", "2P" : "Choi"}
    CD_C_DP = {"SC" : "Kern", "1P" : "Kern", "2P" : "Kern"}
    
    Condenser.set_htc(htc_type="Correlation", Corr_H=CD_H_Corr, Corr_C=CD_C_Corr) # 'User-Defined' or 'Correlation'
    Condenser.set_DP(DP_type="Correlation_Disc", Corr_C=CD_C_DP, Corr_H=CD_H_DP)
    
    # 3.4) Pump
    D_H_rated = 1211 # m
    V_dot_rated = 1298 # m3/h
    eta_rated = 0.867 # -
    
    # Example characteristic curves and parameters
    V_dot_curve =  np.array([76.2, 91.0, 113.7, 136.3, 158.9, 181.8, 204.7, 227.6, 250.2, 272.9, 295.5])* V_dot_rated / 250.2
    eta_is_curve = np.array([40.4, 47.2,  56.0,  62.6,  68.4,  72.8,  76.1,  78.5,  79.2,  78.7,  76.8])* eta_rated / 79.2
    Delta_H_curve = np.array([1406.5, 1394.7, 1370.9, 1342.4, 1309.0, 1270.8, 1232.6, 1177.6, 1105.7, 1014.6, 918.7])* D_H_rated / 1105.7
    NPSH_r_curve = np.array([1.1, 1.1, 1.25, 1.4, 1.6, 1.8, 1.9, 2, 3, 3.85, 4.7])  # m, increases again near max flow
    # Reference point: water at 20°C and 1 atm for a rated speed of 2900 RPM
    
    Pump = PumpCurveSimilarity()
    N_pp_rated = 2900 # RPM
    
    # Set Parameters
    Pump.set_parameters(
        V_dot_curve = V_dot_curve,
        Delta_H_curve = Delta_H_curve,
        eta_is_curve = eta_is_curve,
        NPSH_r_curve = NPSH_r_curve,
        N_rot_rated = N_pp_rated,
        mode = "M_N",  # Mode can be "M_N", "P_M", or "P_N"
    )
    
    # 3.5) Recuperator
    
    # PCHE parameter names of hex_MB (as hex_MB_PCHE_example 'TCO2_recup', same geometry): D_c -> D_ch,
    # k_cond -> k_wall, L_c -> L_ch, N_c -> n_ch_p, N_p -> n_p; type_channel is now passed to the model
    params_REC = {'alpha': 32.62, # Channel zigzag angle
              'D_ch': 2.42*1e-3, # Channel diameter
              'C_V_tot' : 1, 
              'H_V_tot' : 1, 
              'k_wall': 60, # plate conductivity
              'L_ch': 0.7432303013776589, # channel length
              'n_ch_p': 736, # n channels per plate
              'n_p': 563, # n plates
              'R_p': 1, # n_hot_channel_row / n_cold_channel_row
              't_2': 0.0012282802564224898, # Ridge between two channels (channel pitch = D_ch + t_2)
              't_3': 0.0009428803890487963, # Solid between two stacked channel layers
              'type_channel' : 'Zigzag',
              "AS_Type" : "HEOS"} 
    
    Recuperator.set_parameters(**params_REC,
        Flow_Type = 'CounterFlow', H_DP_ON = True, C_DP_ON = True, n_disc = 20)
    
    # Thome_Condensation -> 'Thome', Flow_boiling -> None (automatic), Darcy_Weisbach -> 'Haaland'
    # (pipe friction factor on the equivalent channel, as hex_MB_PCHE_example), Choi_DP -> 'Choi'
    REC_Corr_H = {"1P" : "Gnielinski", "SC" : "Gnielinski", "2P" : "Thome"}
    REC_Corr_C = {"1P" : "Gnielinski", "SC" : "Gnielinski", "2P" : None}   
    
    REC_Corr_H_DP = {"SC" : "Haaland", "1P" : "Haaland", "2P" : "Choi"}
    REC_Corr_C_DP = {"SC" : "Haaland", "1P" : "Haaland", "2P" : "Choi"}  
    
    Recuperator.set_htc(htc_type = 'Correlation', Corr_H = REC_Corr_H, Corr_C = REC_Corr_C) # 'User-Defined' or 'Correlation'
    Recuperator.set_DP(DP_type="Correlation_Disc", Corr_C=REC_Corr_C_DP, Corr_H=REC_Corr_H_DP)
    
    #%%
    
    # -------- 4) Add components to circuit --------
    CO2_TC.add_component(Turbine, "Turbine")
    CO2_TC.add_component(Condenser, "Condenser")
    CO2_TC.add_component(Pump, "Pump")
    CO2_TC.add_component(GasHeater, "GasHeater")
    CO2_TC.add_component(Recuperator, "Recuperator")
    
    # -------- 5) Link components with mass connectors --------
    CO2_TC.link_components("Turbine", "m-ex", "Recuperator", "m-su_H")
    CO2_TC.link_components("Recuperator", "m-ex_H", "Condenser", "m-su_H")
    CO2_TC.link_components("Condenser", "m-ex_H", "Pump", "m-su")
    CO2_TC.link_components("Pump", "m-ex", "Recuperator", "m-su_C")
    CO2_TC.link_components("Recuperator", "m-ex_C", "GasHeater", "m-su_C")
    CO2_TC.link_components("GasHeater", "m-ex_C", "Turbine", "m-su")

    # -------- 6) Add fluid sources --------
    CD_source = MassConnector('Water')
    T_su_w_cd = 10 + 273.15
    P_su_w_cd = 1e5
    m_dot_w_cd = 4542 # kg/s
    # m_dot_w_cd = 800 # kg/s
    GH_source = MassConnector('Water')
    T_su_w_gh = 135+273.15
    P_su_w_gh = 40e5
    m_dot_w_gh = 192.24 # kg/s
    # m_dot_w_gh = 230.69 # kg/s
    
    CO2_TC.add_source("CD_Water", CD_source, CO2_TC.components["Condenser"], "m-su_C")
    CO2_TC.set_source_properties(T=T_su_w_cd, fluid='Water', P=P_su_w_cd, m_dot = m_dot_w_cd, target="CD_Water")
    CO2_TC.add_source("GH_Water", GH_source, CO2_TC.components["GasHeater"], "m-su_H")
    CO2_TC.set_source_properties(T=T_su_w_gh, fluid='Water', P=P_su_w_gh, m_dot = m_dot_w_gh, target="GH_Water")

    # -------- 7) Set cycle inputs --------
    # Set Inputs
    Pump.set_inputs(
        fluid="CO2",  # Actual fluid type
        N_rot= N_pp,
    )
    
    N_turb = Turb_params['N_rot_rated'] # RPM
    
    # Turbine.set_inputs(
    #       N_rot = N_turb, 
    #     )
    
    Turbine.set_inputs(
          N_rot = N_exp, 
        )
    # -------- 8) Set cycle guesses --------
    
    P_LP_guess = PropsSI("P", "T", T_su_w_cd+SC_target+10, "Q", 0, fluid)
    P_HP_guess = P_high
    
    T_sat_LP_guess = PropsSI("T", "P", P_LP_guess, "Q", 0.5, fluid)
    h_SC_guess = PropsSI("H", "P", P_LP_guess, "T", T_sat_LP_guess - SC_target, fluid)
    
    h_su_exp_guess = PropsSI("H", "P", P_HP_guess, "T", T_su_w_gh - 10, fluid) # J/kg
    
    CO2_TC.set_cycle_guess(target="Pump:su", m_dot = mdot_CO2_guess, h=h_SC_guess, p=P_LP_guess)
    CO2_TC.set_cycle_guess(target="Pump:ex", p=P_HP_guess)
    
    CO2_TC.set_cycle_guess(target="Turbine:su", m_dot = mdot_CO2_guess, p=P_HP_guess, h = h_su_exp_guess)
    CO2_TC.set_cycle_guess(target="Turbine:ex", p=P_LP_guess)

    CO2_TC.set_iteration_variable(
        it_var  = 'Turbine:ex-p',
        objective = 'Pump:su-SC',
        target_value = SC_target,
        obj_type = "Target_val",
        damping_factor = 0.05,
        tol = 0.1
    )

    return CO2_TC

#%%

case_study = "Simulation"

if case_study == "Simulation":

    # # # -------- 8) Solve — swap method here for comparison --------
    METHOD = 'wegstein'   # <-- change to compare: 'successive_substitution',

    SC_target = 3 # K
    mdot_guess = 280 # kg/s
    P_high_guess = 140*1e5 # Pa
    # N_pp = 3200 rpm (before 2026-12-09): high pressure ~174 bar, the turbine exhaust (304.5 K) becomes colder
    # than the pump outlet (305.8 K): reversed recuperator, hex_MB raises -> no convergence. Rated speed 2900 rpm:
    # converged in 22 iterations.
    CO2_TC = CO2_OD_TC(mdot_guess, P_high_guess, SC_target, mute_print=0, N_pp = 2900, N_exp = 3000)
    CO2_TC.solve(method=METHOD, max_iter=200, tol = 1*1e-3, oscillation_window = 8)

    W_pp = CO2_TC.components['Pump'].model.W.W_dot
    W_turb = CO2_TC.components['Turbine'].model.W.W_dot
    Q_gh = CO2_TC.components['GasHeater'].model.Q.Q_dot

    eta = (W_turb - W_pp)/Q_gh

    print(f"\n")

    print(f"SC : {CO2_TC.components['Pump'].model.su.SC}")
    print(f"N_pp : {CO2_TC.components['Pump'].model.W.N_rot}")
    print(f"W_pp : {W_pp}")
    
    print(f"\n")
    
    print(f"N_turb : {CO2_TC.components['Turbine'].model.W.N_rot}")
    print(f"W_turb : {W_turb}")
    
    print(f"\n")

    print(f"Q_gh : {Q_gh}")
    print(f"eta : {eta}")

    # -*- coding: utf-8 -*-
    """
    Created on Fri May 22 12:05:06 2026
    
    @author: Basile
    """
    
    """
    plot_snapshot_history.py
    
    Plots the CO2_TC snapshot history: pressure and enthalpy convergence
    across solver iterations for each component stream.
    
    Usage:
        python plot_snapshot_history.py
    
    Requires: matplotlib, numpy
        pip install matplotlib numpy
    """
    
    import matplotlib.pyplot as plt
    import matplotlib.ticker as ticker
    import numpy as np
    
    # ── Snapshot data ──────────────────────────────────────────────────────────────
    
    snapshot_history = CO2_TC._snapshot_history
    
    # ── Extract time series ────────────────────────────────────────────────────────
    
    # Streams to plot: (component, port, label)
    streams = [
        ("Turbine",    "ex",   "Turbine ex"),
        ("Condenser",  "ex_H", "Condenser ex_H"),
        ("Pump",       "ex",   "Pump ex"),
        ("GasHeater",  "ex_C", "GasHeater ex_C"),
        ("Recuperator","ex_H", "Recuperator ex_H"),
        ("Recuperator","ex_C", "Recuperator ex_C"),
    ]
    
    n = len(snapshot_history)
    iters = np.arange(n)
    
    data = {}
    for comp, port, label in streams:
        ps, hs = [], []
        for snap in snapshot_history:
            ps.append(snap[comp][port]["p"])
            hs.append(snap[comp][port]["h"])
        data[label] = {"p": np.array(ps), "h": np.array(hs)}
    
    # ── Colours ────────────────────────────────────────────────────────────────────
    
    colors = [
        "#378ADD",  # blue   – Turbine
        "#1D9E75",  # teal   – Condenser
        "#D85A30",  # coral  – Pump
        "#BA7517",  # amber  – GasHeater
        "#7F77DD",  # purple – Recuperator ex_H
        "#D4537E",  # pink   – Recuperator ex_C
    ]
    
    # ── Plot ───────────────────────────────────────────────────────────────────────
    
    fig, (ax_p, ax_h, ax_it) = plt.subplots(3, 1, figsize=(11, 12), sharex=True)
    fig.suptitle("CO₂ Transcritical Cycle — Snapshot History", fontsize=14, fontweight="medium", y=0.98)

    
    for (label, series), color in zip(data.items(), colors):
        ax_p.plot(iters, series["p"] / 1e6, label=label, color=color, linewidth=1.8, marker="o", markersize=3)
        ax_h.plot(iters, series["h"] / 1e3,  label=label, color=color, linewidth=1.8, marker="o", markersize=3)
    
    # Pressure axes
    ax_p.set_ylabel("Pressure (MPa)")
    ax_p.set_title("Pressure convergence", fontsize=11, fontweight="medium")
    ax_p.yaxis.set_major_formatter(ticker.FormatStrFormatter("%.2f"))
    ax_p.grid(True, linestyle="--", linewidth=0.5, alpha=0.5)
    ax_p.legend(fontsize=8, ncol=3, loc="upper right", framealpha=0.8)
    
    # Enthalpy axes
    ax_h.set_ylabel("Enthalpy (kJ/kg)")
    ax_h.set_title("Enthalpy convergence", fontsize=11, fontweight="medium")
    ax_h.set_xlabel("Solver iteration")
    ax_h.xaxis.set_major_locator(ticker.MaxNLocator(integer=True))
    ax_h.yaxis.set_major_formatter(ticker.FormatStrFormatter("%.1f"))
    ax_h.grid(True, linestyle="--", linewidth=0.5, alpha=0.5)
    ax_h.legend(fontsize=8, ncol=3, loc="upper right", framealpha=0.8)
    
    # Iteration variable objectives 
    it_colors = ["#E63946", "#2A9D8F", "#E9C46A", "#F4A261"]
    for (it_var_name, hist), color in zip(CO2_TC.it_var_obj_hist.items(), it_colors):
        it_var     = CO2_TC.it_vars[it_var_name]
        target_val = it_var.target_value
        obj_prop   = it_var.obj_prop_name
        iters_it   = np.arange(len(hist))
    
        ax_it.plot(iters_it, hist, label=f"{it_var_name} ({obj_prop})",
                   color=color, linewidth=1.8, marker="o", markersize=3)
        ax_it.axhline(target_val, color=color, linewidth=1.2,
                      linestyle="--", alpha=0.7, label=f"Target={target_val}")
    
    ax_it.set_ylabel("Objective value")
    ax_it.set_title("Iteration variable convergence", fontsize=11, fontweight="medium")
    ax_it.set_xlabel("Solver iteration")
    ax_it.xaxis.set_major_locator(ticker.MaxNLocator(integer=True))
    ax_it.grid(True, linestyle="--", linewidth=0.5, alpha=0.5)
    ax_it.legend(fontsize=8, ncol=2, loc="upper right", framealpha=0.8)
    
    plt.tight_layout()
    plt.show()

elif case_study == "Sensitivity":

    # 2026-12-09: the pump and turbine speeds are INPUTS of CO2_OD_TC (pump 'M_N', turbine map 'P_N'); the
    # cycle computes the high pressure and the flow rate, the low pressure meets SC_target. The former sweep on
    # (P_high, m_dot) looking for N_pump = 2900 rpm is replaced by a sweep on (N_pp, N_exp).

    # -------- FIXED INPUTS AND GUESSES --------
    SC_target    = 3          # K
    mdot_guess   = 280        # kg/s, guess only
    P_high_guess = 140*1e5    # Pa, guess only

    import numpy as np
    import matplotlib.pyplot as plt

    # -------- SWEEP RANGES --------
    # turbine map: N in [859, 4297] rpm; N_pp = 3200 rpm already gives a reversed recuperator
    N_pp_sweep  = np.linspace(2600, 3100, 20)    # rpm
    N_exp_sweep = np.linspace(2000, 4000, 20)    # rpm

    from joblib import Parallel, delayed
    from tqdm import tqdm

    # -------- SINGLE POINT EVALUATION --------
    def evaluate_point(i, j, N_pp, N_exp):
        try:
            CO2_TC = CO2_OD_TC(mdot_guess, P_high_guess, SC_target, N_pp, N_exp, mute_print=1)
            CO2_TC.solve(method='wegstein', max_iter=100, tol = 1*1e-3, oscillation_window = 8)
        except Exception as e:
            print(f"  [{i+1}/{len(N_pp_sweep)}, {j+1}/{len(N_exp_sweep)}]"
                  f" [EXCEPTION] N_pp={N_pp:.0f} rpm | N_exp={N_exp:.0f} rpm — {e}")
            return i, j, np.nan, np.nan, np.nan, np.nan

        if not CO2_TC.converged:
            print(f"  [{i+1}/{len(N_pp_sweep)}, {j+1}/{len(N_exp_sweep)}]"
                  f" [NOT CONVERGED] N_pp={N_pp:.0f} rpm | N_exp={N_exp:.0f} rpm")
            return i, j, np.nan, np.nan, np.nan, np.nan

        P_high_actual = CO2_TC.components["Pump"].model.ex.p
        m_dot_actual  = CO2_TC.components["Pump"].model.su.m_dot
        SC_actual     = CO2_TC.components["Pump"].model.su.SC

        if SC_actual is None:
            SC_actual = 0

        W_dot_turb = CO2_TC.components["Turbine"].model.W.W_dot
        W_dot_pp   = CO2_TC.components["Pump"].model.W.W_dot
        Q_dot_gh   = CO2_TC.components["GasHeater"].model.Q.Q_dot
        eta        = (W_dot_turb - W_dot_pp) / Q_dot_gh

        print(f"  [{i+1}/{len(N_pp_sweep)}, {j+1}/{len(N_exp_sweep)}]"
              f" N_pp={N_pp:.0f} rpm | N_exp={N_exp:.0f} rpm"
              f" | P_HP={P_high_actual/1e5:.1f} bar | m={m_dot_actual:.1f} kg/s | SC={SC_actual:.2f} K"
              f" | eta={eta:.4f}")

        return i, j, eta, P_high_actual, m_dot_actual, SC_actual


    # -------- BUILD TASK LIST --------
    tasks = [
        (i, j, N_pp, N_exp)
        for i, N_pp in enumerate(N_pp_sweep)
        for j, N_exp in enumerate(N_exp_sweep)
    ]

    # -------- RUN IN PARALLEL --------
    results = Parallel(n_jobs=-2, backend='loky', verbose=0)(
        delayed(evaluate_point)(i, j, N_pp, N_exp)
        for i, j, N_pp, N_exp in tqdm(tasks, desc="2D Sweep", unit="pt", total=len(tasks))
    )

    # -------- FILL ARRAYS --------
    eta_2D    = np.full((len(N_pp_sweep), len(N_exp_sweep)), np.nan)
    P_high_2D = np.full((len(N_pp_sweep), len(N_exp_sweep)), np.nan)
    mdot_2D   = np.full((len(N_pp_sweep), len(N_exp_sweep)), np.nan)
    SC_2D     = np.full((len(N_pp_sweep), len(N_exp_sweep)), np.nan)

    for i, j, eta, P_high_actual, m_dot_actual, SC_actual in results:
        eta_2D[i, j]    = eta
        P_high_2D[i, j] = P_high_actual
        mdot_2D[i, j]   = m_dot_actual
        SC_2D[i, j]     = SC_actual

    # Best converged point (seed of the PSO case if run in the same session)
    if np.all(np.isnan(eta_2D)):
        print("No converged point in the sweep.")
    else:
        i_best, j_best = np.unravel_index(np.nanargmax(eta_2D), eta_2D.shape)
        print(f"Best point: N_pp={N_pp_sweep[i_best]:.0f} rpm | N_exp={N_exp_sweep[j_best]:.0f} rpm"
              f" | eta={eta_2D[i_best, j_best]:.4f}")

    # -------- PLOT --------
    N_exp_grid, N_pp_grid = np.meshgrid(N_exp_sweep, N_pp_sweep)

    fig, axes = plt.subplots(1, 4, figsize=(20, 5))
    fig.suptitle("2D Sensitivity Analysis (pump and turbine speeds)", fontsize=14)

    datasets = [
        (eta_2D,          "eta [-]",        "Efficiency"),
        (P_high_2D / 1e5, "P_HP [bar]",     "High pressure"),
        (mdot_2D,         "m_dot [kg/s]",   "Mass flow rate"),
        (SC_2D,           "SC [K]",         "Subcooling"),
    ]

    for ax, (data, label, title) in zip(axes, datasets):
        cf = ax.contourf(N_exp_grid, N_pp_grid, data, levels=20, cmap='viridis')
        fig.colorbar(cf, ax=ax, label=label)

        # Overlay contour lines for readability
        cs = ax.contour(N_exp_grid, N_pp_grid, data, levels=10, colors='white',
                        linewidths=0.5, alpha=0.5)
        ax.clabel(cs, inline=True, fontsize=7, fmt='%.3g')

        ax.set_xlabel("N_exp [rpm]")
        ax.set_ylabel("N_pp [rpm]")
        ax.set_title(title)

    plt.tight_layout()
    plt.show()


elif case_study == "Optimization_minimize":

    # 2026-12-09: decision variables = pump and turbine speeds (inputs of CO2_OD_TC). The subcooling is imposed
    # by the cycle solver (SC_target) and the pump speed is an input: the former constraints on N_pump and SC
    # are no longer needed. Maximise the efficiency within speed bounds.

    # -------- FIXED INPUTS AND GUESSES --------
    SC_target    = 3          # K
    mdot_guess   = 280        # kg/s, guess only
    P_high_guess = 140*1e5    # Pa, guess only

    # -------- INITIAL POINT --------
    N_pp_0  = 2900   # rpm
    N_exp_0 = 3000   # rpm

    #%% Minimize

    import numpy as np
    import matplotlib.pyplot as plt
    from scipy.optimize import minimize

    # -------- SCALING FACTORS --------
    N_scale = 1e3    # rpm

    x0 = [N_pp_0 / N_scale,
          N_exp_0 / N_scale]

    # -------- BOUNDS --------
    bounds = [(2.6, 3.1),    # N_pp in krpm (3.2 krpm: reversed recuperator)
              (2.0, 4.0)]    # N_exp in krpm (turbine map: 0.86 - 4.30 krpm)

    # -------- CACHE --------
    _cache = {'x': None, 'result': None}

    # -------- CORE EVALUATION --------
    def evaluate_cycle(x):
        x = np.asarray(x)

        # Return cached result if x unchanged
        if _cache['x'] is not None and np.allclose(x, _cache['x'], rtol=0, atol=1e-12):
            return _cache['result']

        N_pp  = x[0] * N_scale
        N_exp = x[1] * N_scale

        try:
            CO2_TC = CO2_OD_TC(mdot_guess, P_high_guess, SC_target, N_pp, N_exp, mute_print=1)
            CO2_TC.solve(method='wegstein', max_iter=100, tol = 1*1e-3, oscillation_window = 8)
        except Exception as e:
            print(f"  [EXCEPTION] {e}")
            _cache['x']      = x.copy()
            _cache['result'] = None
            return None

        if not CO2_TC.converged:
            print(f"  [NOT CONVERGED] N_pp={N_pp:.1f} rpm | N_exp={N_exp:.1f} rpm")
            _cache['x']      = x.copy()
            _cache['result'] = None
            return None

        P_high_actual = CO2_TC.components["Pump"].model.ex.p
        m_dot_actual  = CO2_TC.components["Pump"].model.su.m_dot
        SC_actual     = CO2_TC.components["Pump"].model.su.SC
        W_dot_turb    = CO2_TC.components["Turbine"].model.W.W_dot
        W_dot_pp      = CO2_TC.components["Pump"].model.W.W_dot
        Q_dot_gh      = CO2_TC.components["GasHeater"].model.Q.Q_dot
        eta           = (W_dot_turb - W_dot_pp) / Q_dot_gh

        print(f"  N_pp={N_pp:.1f} rpm | N_exp={N_exp:.1f} rpm"
              f" | P_HP={P_high_actual/1e5:.2f} bar | mdot={m_dot_actual:.2f} kg/s"
              f" | SC={SC_actual} K | eta={eta:.4f}")

        result = (eta, P_high_actual, m_dot_actual, SC_actual)
        _cache['x']      = x.copy()
        _cache['result'] = result
        return result


    # -------- OBJECTIVE --------
    def efficiency_objective(x):
        out = evaluate_cycle(x)
        if out is None:
            return 1e6
        eta = out[0]
        return -eta


    # -------- SOLVE --------
    # derivative-free method: each evaluation is a converged cycle (residual noise ~ solver tolerance)
    result = minimize(
        efficiency_objective,
        x0,
        method  = 'Nelder-Mead',
        bounds  = bounds,
        options = {
            'maxiter' : 100,
            'disp'    : True,
            'xatol'   : 1e-3,    # krpm (1 rpm)
            'fatol'   : 1e-5,    # efficiency
        }
    )

    # -------- RESULTS --------
    N_pp_sol  = result.x[0] * N_scale
    N_exp_sol = result.x[1] * N_scale

    # Re-evaluate solution point to get all outputs
    out_sol = evaluate_cycle(result.x)
    if out_sol is not None:
        eta_sol, P_HP_sol, m_dot_sol, SC_sol = out_sol
    else:
        eta_sol, P_HP_sol, m_dot_sol, SC_sol = (np.nan, np.nan, np.nan, np.nan)

    print(f"\nOptimization converged : {result.success}")
    print(f"  Message              : {result.message}")
    print(f"  Iterations           : {result.nit}")
    print(f"  Function evals       : {result.nfev}")
    print(f"  N_pp                 = {N_pp_sol:.1f} rpm")
    print(f"  N_exp                = {N_exp_sol:.1f} rpm")
    print(f"  Efficiency           = {eta_sol:.4f}")
    print(f"  P_HP                 = {P_HP_sol/1e5:.3f} bar")
    print(f"  m_dot                = {m_dot_sol:.3f} kg/s")
    print(f"  SC                   = {SC_sol} K  (target: {SC_target})")

#%% PSO

elif case_study == "Optimization_PSO":

    # 2026-12-09: particles = (N_pp, N_exp), inputs of CO2_OD_TC; fitness = -eta (SC imposed by the solver,
    # no penalty needed any more).

    # -------- FIXED INPUTS AND GUESSES --------
    SC_target    = 3          # K
    mdot_guess   = 280        # kg/s, guess only
    P_high_guess = 140*1e5    # Pa, guess only

    import pyswarms as ps
    from pyswarms.single import GlobalBestPSO
    import numpy as np
    import matplotlib.pyplot as plt
    from joblib import Parallel, delayed
    from tqdm import tqdm

    # -------- BOUNDS --------
    # pyswarms expects (min_bound, max_bound) as arrays of shape (n_dims,)
    N_pp_lo,  N_pp_hi  = 2600, 3100    # rpm (3200 rpm: reversed recuperator)
    N_exp_lo, N_exp_hi = 2000, 4000    # rpm (turbine map: 859 - 4297 rpm)

    min_bounds = np.array([N_pp_lo,  N_exp_lo])
    max_bounds = np.array([N_pp_hi,  N_exp_hi])
    bounds     = (min_bounds, max_bounds)

    # -------- SINGLE PARTICLE EVALUATION --------
    def evaluate_particle(x):
        """
        x : array [N_pp_rpm, N_exp_rpm]
        Returns fitness (scalar) — pyswarms minimises this.
        """
        N_pp  = x[0]
        N_exp = x[1]

        try:
            CO2_TC = CO2_OD_TC(mdot_guess, P_high_guess, SC_target, N_pp, N_exp, mute_print=1)
            CO2_TC.solve(method='wegstein', max_iter=100, tol = 1*1e-3, oscillation_window = 8)
        except Exception as e:
            return np.inf

        if not CO2_TC.converged:
            return np.inf

        W_dot_turb    = CO2_TC.components["Turbine"].model.W.W_dot
        W_dot_pp      = CO2_TC.components["Pump"].model.W.W_dot
        Q_dot_gh      = CO2_TC.components["GasHeater"].model.Q.Q_dot
        eta           = (W_dot_turb - W_dot_pp) / Q_dot_gh

        fitness = -eta

        return fitness


    # -------- BATCH OBJECTIVE (pyswarms interface) --------
    # pyswarms passes the entire swarm at once: particles shape (n_particles, n_dims)
    # Must return array of shape (n_particles,)
    def batch_objective(particles):
        """Parallel evaluation of all particles in the swarm."""
        results = Parallel(n_jobs=-1, backend='loky', verbose=0, return_as='generator')(
            delayed(evaluate_particle)(particles[i])
            for i in range(len(particles))
        )
        fitnesses = np.array(list(tqdm(
            results,
            desc="Evaluating swarm",
            unit="particle",
            total=len(particles),
            leave=False,
        )))
        return fitnesses


    # -------- PSO HYPERPARAMETERS --------
    options = {
        'c1': 1.5,   # cognitive weight
        'c2': 1.5,   # social weight
        'w' : 0.7,   # inertia
    }

    # -------- INITIALISE OPTIMIZER --------
    optimizer = GlobalBestPSO(
        n_particles = 50,
        dimensions  = 2,
        options     = options,
        bounds      = bounds,
        init_pos    = None,   # replace with np.array([...]) to seed particles
    )

    # Seed one particle at the best point of the 2D sweep ('Sensitivity' case run in the same session)
    try:
        init_pos = np.random.uniform(
            low  = min_bounds,
            high = max_bounds,
            size = (50, 2)
        )
        init_pos[0] = [N_pp_sweep[i_best], N_exp_sweep[j_best]]

        optimizer = GlobalBestPSO(
            n_particles = 50,
            dimensions  = 2,
            options     = options,
            bounds      = bounds,
            init_pos    = init_pos,
        )
        print(f"  Seeded particle 0 at N_pp={init_pos[0,0]:.0f} rpm | N_exp={init_pos[0,1]:.0f} rpm")
    except NameError:
        print("  No 2D map available — random initialisation")

    # -------- RUN OPTIMISATION --------
    best_fitness, best_pos = optimizer.optimize(
        batch_objective,
        iters = 30,
    )

    # -------- RESULTS --------
    N_pp_sol  = best_pos[0]
    N_exp_sol = best_pos[1]

    # Re-evaluate best position to extract all outputs
    CO2_TC_sol = CO2_OD_TC(mdot_guess, P_high_guess, SC_target, N_pp_sol, N_exp_sol, mute_print=1)
    CO2_TC_sol.solve(method='wegstein', max_iter=100, tol = 1*1e-3, oscillation_window = 8)

    P_HP_sol   = CO2_TC_sol.components["Pump"].model.ex.p
    m_dot_sol  = CO2_TC_sol.components["Pump"].model.su.m_dot
    SC_sol     = CO2_TC_sol.components["Pump"].model.su.SC
    W_dot_turb = CO2_TC_sol.components["Turbine"].model.W.W_dot
    W_dot_pp   = CO2_TC_sol.components["Pump"].model.W.W_dot
    Q_dot_gh   = CO2_TC_sol.components["GasHeater"].model.Q.Q_dot
    eta_sol    = (W_dot_turb - W_dot_pp) / Q_dot_gh

    print(f"\nPSO Optimisation Results")
    print(f"  N_pp       = {N_pp_sol:.1f} rpm")
    print(f"  N_exp      = {N_exp_sol:.1f} rpm")
    print(f"  Efficiency = {eta_sol:.4f}")
    print(f"  P_HP       = {P_HP_sol/1e5:.3f} bar")
    print(f"  m_dot      = {m_dot_sol:.3f} kg/s")
    print(f"  SC         = {SC_sol} K    (target: {SC_target})")
    print(f"  Fitness    = {best_fitness:.4e}")

    # -------- CONVERGENCE PLOT --------
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(optimizer.cost_history, 'o-')
    ax.set_xlabel("Iteration")
    ax.set_ylabel("Best fitness [-]")
    ax.set_title("PSO Convergence")
    plt.tight_layout()
    plt.show()
