# -*- coding: utf-8 -*-
"""
Created on Wed Dec 17 12:50:00 2025

@author: Basile
"""

import os

import matplotlib.pyplot as plt
import numpy as np

from labothappy.toolbox.turbomachinery.mean_line_axial_turbine_mapping import map_plot_speed, plot_power_eta_vs_mdot
from labothappy.component.expander.axial_ML_turbine import AxialTurbineMeanLine, generate_map_processes

if __name__ == "__main__":

    solve_type    = "mean_line"   # "map" or "mean_line"
    map_mode      = "P_N"   # "M_N", "P_N", or "P_M"
    case_study    = "Salah_Case" # "Salah_Case" / "TCO2_ORC"
    map_generation = False
    map_plots     = True    # figures of the saved map (2026-12-23: no new generation needed)

    # Map at several inlet states (2026-12-23): 1 + n levels between -range and +range around P_su, T_su of the inputs.
    # inlet_map = False: map at the inlet state of the inputs only (former file).
    inlet_map   = True
    P_su_range  = 0.20      # [-] of P_su
    T_su_range  = 0.20      # [-] of T_su in deg C
    n_P_su      = 3         # number of P_su levels
    n_T_su      = 5         # number of T_su levels
    n_m, n_N    = (30, 30) if inlet_map else (30, 30)   # mass flows and speeds of each map

    # -------------------------------------------------------------------------
    # Operating point — set all three so any mode can pick what it needs
    # -------------------------------------------------------------------------
    
    if case_study == "Salah_Case":
        m_dot_op = 655.18   # kg/s
        N_rot_op = 5061.69  # RPM
        P_ex_op  = 100*1e5   # Pa
        P_su_op = 250*1e5 # Pa
        T_su_op = 923 # K
        Wdot_rated = 100000000 # W
        
    elif case_study == "TCO2_ORC":
        m_dot_op = 318.437   # kg/s
        N_rot_op = 2864.775  # RPM
        P_ex_op  = 5220928   # Pa
        
        # Turb.set_inputs(
        #     mdot = 655.18, # kg/s
        #     W_dot = 100*1e6, # W
        #     p0_su = 250*1e5, # Pa
        #     T0_su = 923, # K
        #     p_ex = 100*1e5, # Pa
        #     )
    
    #%%
    if case_study == "Salah_Case":
        Turb_OD = AxialTurbineMeanLine('CO2')

        Turb_OD.set_inputs(
            m_dot = m_dot_op,
            P_su  = P_su_op,
            T_su  = T_su_op,
            N_rot = N_rot_op,
            fluid = 'CO2',
        )
        
        turb_params = {'type': 'Axial Turbine',
         'mdot_rated': m_dot_op,
         'Wdot_rated': Wdot_rated,
         'N_rot_rated': N_rot_op,
         'total_to_static_efficiency': np.float64(0.8963776198253018),
         'total_to_total_efficiency': np.float64(0.9110771861749712),
         'DP_rated': 2.5,
         'n_stages': 4,
         'p0_su': 25000000.0,
         'T0_su': 923,
         'p_ex': 10000000.0,
         'r_m': np.float64(0.32569738265669684),
         'delta_tip': 0.0004,
         'N_lw': 0,
         'D_lw': 0,
         'e_blade': 2e-06,
         'stator': {'h_blade_S': [np.float64(0.036476075246256845),
           np.float64(0.04337434440817064),
           np.float64(0.05203284168626053),
           np.float64(0.06296593088353603),
           np.float64(0.06958292538946932)],
          'chord_S': [np.float64(0.034636800586972986),
           np.float64(0.03988581107308258),
           np.float64(0.04633349751614351),
           np.float64(0.05427242796893694),
           np.float64(0.059005546131487875)],
          'xhi_S1': [np.float64(-0.16122403633175972),
           np.float64(-0.16122403633175972),
           np.float64(-0.16122403633175972),
           np.float64(-0.16122403633175972),
           np.float64(-0.16122403633175972)],
          'xhi_S2': [np.float64(1.1948278599705535),
           np.float64(1.1948278599705535),
           np.float64(1.1948278599705535),
           np.float64(1.1948278599705535),
           np.float64(-0.08917819438678976)],
          'pitch_S': [np.float64(0.034125765739468045),
           np.float64(0.03929733179572664),
           np.float64(0.045649888423032345),
           np.float64(0.05347168709562257),
           np.float64(0.058134972355670035)],
          'o_S': [np.float64(0.012418107866899905),
           np.float64(0.01430000161304207),
           np.float64(0.01661164888949383),
           np.float64(0.019457942226058064),
           np.float64(0.05735408554292396)],
          't_TE_S': [np.float64(0.0006209053933449953),
           np.float64(0.0007150000806521035),
           np.float64(0.0008305824444746915),
           np.float64(0.0009728971113029032),
           np.float64(0.0028677042771461984)],
          't_blade_S': [0.007513319323528133,
           0.00798574607685304,
           0.009179752134121694,
           0.010752640382872661,
           0.008850831919723181],
          'n_blade_S': [60, 52, 45, 38, 35],
          'R_c_S': [np.float64(0.02737234802063363),
           np.float64(0.03152047196265225),
           np.float64(0.03661587090991422),
           np.float64(0.042889751972335396),
           np.float64(0.36638147691790657)],
          'e_S': [np.float64(0.08531441434867011),
           np.float64(0.0982433294893166),
           np.float64(0.11412472105758086),
           np.float64(0.13367921773905642),
           None]},
         'rotor': {'h_blade_R': [np.float64(0.03982602510818134),
           np.float64(0.04754771076971451),
           np.float64(0.05726584560441548),
           np.float64(0.06957651136888718),
           None],
          'chord_R': [np.float64(0.0326325035926009),
           np.float64(0.03773185304249065),
           np.float64(0.04399961182858769),
           np.float64(0.05173199673834904),
           None],
          'xhi_R1': [np.float64(0.19765826399948028),
           np.float64(0.19765826399948028),
           np.float64(0.19765826399948028),
           np.float64(0.19765826399948028),
           None],
          'xhi_R2': [np.float64(-1.2184715086682238),
           np.float64(-1.2184715086682238),
           np.float64(-1.2184715086682238),
           np.float64(-1.2184715086682238),
           None],
          'pitch_R': [np.float64(0.03172181682150264),
           np.float64(0.0366788569302766),
           np.float64(0.04277169916439239),
           np.float64(0.05028829368509036),
           None],
          'o_R': [np.float64(0.011665749273683815),
           np.float64(0.0134887087647478),
           np.float64(0.015729361318391148),
           np.float64(0.018493601070603875),
           None],
          't_TE_R': [np.float64(0.0005832874636841908),
           np.float64(0.0006744354382373901),
           np.float64(0.0007864680659195574),
           np.float64(0.0009246800535301938),
           None],
          't_blade_R': [0.008946380715131376,
           0.009709500598946158,
           0.010628991618625922,
           0.011766686845982515,
           None],
          'n_blade_R': [65, 56, 48, 41, None],
          'R_c_R': [np.float64(0.02530145426015047),
           np.float64(0.029255210259802406),
           np.float64(0.034114886802550044),
           np.float64(0.040110154145769274),
           None],
          'e_R': [np.float64(0.07930454205375659),
           np.float64(0.0916971423256915),
           np.float64(0.10692924791098098),
           np.float64(0.1257207342127259),
           None]}}
        
        Turb_OD.set_parameters(
            r_m         = turb_params['r_m'],
            nStages     = turb_params['n_stages'],
            mdot_rated  = turb_params['mdot_rated'],
            DP_rated    = turb_params['DP_rated'],
            N_rot_rated = turb_params['N_rot_rated'],
            damping     = 0.3,
            delta_tip   = 0.0004,
            N_lw        = 0,
            D_lw        = 0,
            e_blade     = 2e-06,
            solve_type  = solve_type,
        )
        
        Turb_OD.set_stage_parameters(
            h_blade_S = turb_params['stator']['h_blade_S'],
            chord_S   = turb_params['stator']['chord_S'],
            xhi_S1    = turb_params['stator']['xhi_S1'],
            xhi_S2    = turb_params['stator']['xhi_S2'],
            pitch_S   = turb_params['stator']['pitch_S'],
            o_S       = turb_params['stator']['o_S'],
            t_TE_S    = turb_params['stator']['t_TE_S'],
            t_blade_S = turb_params['stator']['t_blade_S'],
            n_blade_S = turb_params['stator']['n_blade_S'],
            R_c_S     = turb_params['stator']['R_c_S'],
            h_blade_R = turb_params['rotor']['h_blade_R'],
            chord_R   = turb_params['rotor']['chord_R'],
            xhi_R1    = turb_params['rotor']['xhi_R1'],
            xhi_R2    = turb_params['rotor']['xhi_R2'],
            pitch_R   = turb_params['rotor']['pitch_R'],
            o_R       = turb_params['rotor']['o_R'],
            t_TE_R    = turb_params['rotor']['t_TE_R'],
            t_blade_R = turb_params['rotor']['t_blade_R'],
            n_blade_R = turb_params['rotor']['n_blade_R'],
            R_c_R     = turb_params['rotor']['R_c_R'],
        )
        
        # Turb_OD.set_parameters(
        #     r_m        = 0.261423771889,
        #     nStages    = 12,
        #     mdot_rated = 655.18,
        #     DP_rated   = 2.5,
        #     damping    = 0.5,
        #     delta_tip  = 0.0004,
        #     N_lw       = 0,
        #     D_lw       = 0,
        #     e_blade    = 2e-06,
        # )
        
        
        
        # Turb_OD.set_stage_parameters(
        #     h_blade_S = [0.05893535333, 0.06254061127, 0.06644686421, 0.07068270152, 0.07527979324, 0.08027326565, 0.08570212832, 0.09160976073, 0.09804446776, 0.105060115, 0.1127168568, 0.1210819728, 0.1254195395],
        #     chord_S   = [0.008645525688, 0.009066896935, 0.009520522543, 0.01000898242, 0.01053510451, 0.01110199118, 0.0117130487, 0.0123720203, 0.0130830232, 0.01385059029, 0.01467971707, 0.01557591465, 0.01603830059],
        #     xhi_S1    = [-0.6455466816]*13,
        #     xhi_S2    = [1.146678265]*13,
        #     pitch_S   = [0.006966193979, 0.007305716867, 0.007671228935, 0.008064808966, 0.008488735591, 0.008945508564, 0.009437872521, 0.009968843587, 0.01054173924, 0.0111602119, 0.01182828672, 0.01255040431, 0.01292297508],
        #     o_S       = [0.001744270233, 0.001829283609, 0.001920804434, 0.002019353216, 0.002125500504, 0.002239872211, 0.00236315557, 0.002496105791, 0.002639553539, 0.002794413345, 0.00296169307, 0.003142504605, 0.003235792862],
        #     t_TE_S    = [0.0005]*13,
        #     t_blade_S = [0.003025933991, 0.003173413927, 0.00333218289, 0.003503143847, 0.003687286579, 0.003885696912, 0.004099567045, 0.004330207105, 0.00457905812, 0.004847706601, 0.005137900974, 0.005451570129, 0.005613405206],
        #     n_blade_S = [236, 225, 214, 204, 194, 184, 174, 165, 156, 147, 139, 131, 127],
        #     R_c_S     = [0.01352981312, 0.01418923794, 0.01489913922, 0.01566355437, 0.01648690899, 0.01737405813, 0.01833033244, 0.01936158987, 0.02047427367, 0.02167547758, 0.02297301932, 0.02437552349, 0.02509913423],
        #     h_blade_R = [0.06085456338, 0.06461845758, 0.06869830659, 0.07312430505, 0.07792992342, 0.08315231023, 0.08883274986, 0.09501718485, 0.1017568126, 0.1091087686, 0.1171369103, 0.1259127187, None],
        #     chord_R   = [0.008870626618, 0.009309055087, 0.009781089003, 0.01028943789, 0.01083707309, 0.01142725573, 0.01206356808, 0.01274994866, 0.01349073167, 0.01429069144, 0.01515509243, 0.01608974592, None],
        #     xhi_R1    = [0.5693595771]*12 + [None],
        #     xhi_R2    = [-1.17766032]*12  + [None],
        #     pitch_R   = [0.007763880051, 0.008147607851, 0.008560748305, 0.009005672883, 0.009484982197, 0.01000153051, 0.01055845315, 0.01115919723, 0.01180755622, 0.01250770875, 0.01326426248, 0.01408230362, None],
        #     o_R       = [0.00229560867, 0.002409068546, 0.002531225097, 0.002662779514, 0.002804500743, 0.002957232725, 0.003121902507, 0.003299529328, 0.003491234828, 0.00369825454, 0.003921950849, 0.004163827632, None],
        #     t_TE_R    = [0.0005]*12 + [None],
        #     t_blade_R = [0.003104719316, 0.00325816928, 0.003423381151, 0.003601303262, 0.00379297558, 0.003999539504, 0.004222248827, 0.00446248203, 0.004721756085, 0.005001742002, 0.005304282352, 0.00563141107, None],
        #     n_blade_R = [212, 202, 192, 182, 173, 164, 156, 147, 139, 131, 124, 117, None],
        #     R_c_R     = [0.01388208476, 0.01456820328, 0.01530691263, 0.01610245309, 0.01695947464, 0.0178830808, 0.01887887765, 0.01995302875, 0.02111231693, 0.02236421375, 0.02371695786, 0.02517964358, None],
        # )

    #%%
    elif case_study == "TCO2_ORC":
        Turb_OD = AxialTurbineMeanLine('CO2')

        Turb_OD.set_inputs(
            m_dot = m_dot_op,
            P_su  = 15309670,
            T_su  = 406.4,
            fluid = 'CO2',
            N_rot = N_rot_op,
            P_ex  = P_ex_op,
        )

        turb_params = {'type': 'Axial Turbine',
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
            'stator': {
                'h_blade_S': [0.024581131784973807, 0.02731115991390685, 0.030535241526643685, 0.0343428949996286, 0.03884110173212556, 0.04415656370209263, 0.05044235012970171, 0.05396446226956401],
                'chord_S':   [0.017387241421509592, 0.018189646227485024, 0.019157515021682635, 0.020309513815586707, 0.021666371275761282, 0.023250883041521515, 0.025089330758218745, 0.026110623182803244],
                'xhi_S1':    [-0.5493774236565352]*8,
                'xhi_S2':    [1.1268112059950612]*8,
                'pitch_S':   [0.014118294382457852, 0.014769840363216227, 0.015555741716329778, 0.01649115508675976, 0.01759291197811346, 0.01887952225855718, 0.020372326403956538, 0.021201607297417914],
                'o_S':       [0.00407007938170583, 0.004257909709554279, 0.00448447255112079, 0.004754137325719167, 0.005071756287732223, 0.0054426655373106475, 0.005873017193716411, 0.006112085665777279],
                't_TE_S':    [0.0005]*8,
                't_blade_S': [0.0017387241421509593, 0.0018189646227485025, 0.0019157515021682636, 0.002030951381558671, 0.0021666371275761284, 0.0023250883041521517, 0.0025089330758218745, 0.0026110623182803248],
                'n_blade_S': [93, 89, 85, 80, 75, 70, 65, 62],
                'R_c_S':     [0.02593658923532629, 0.02713353838605762, 0.02857731056016104, 0.03029574989120514, 0.03231977738022937, 0.034683397336424615, 0.03742581415244761, 0.03894927848261039],
            },
            'rotor': {
                'h_blade_R': [0.02599623192810525, 0.028975662485097392, 0.03249353115560146, 0.03664835013019067, 0.041556335411602884, 0.04735747516384924, 0.054218932168004906, None],
                'chord_R':   [0.017804442744401783, 0.018691926981905842, 0.019754111574023726, 0.0210108023910845, 0.02248355410347207, 0.02419698360942641, 0.02617885482072475, None],
                'xhi_R1':    [0.5033968740474793]*7 + [None],
                'xhi_R2':    [-1.1544956444218015]*7 + [None],
                'pitch_R':   [0.015148494029818542, 0.015903589253319174, 0.01680732419089942, 0.017876550204477332, 0.01912960658162921, 0.02058743803494024, 0.022273666839919944, None],
                'o_R':       [0.004776675516045738, 0.005014774752793548, 0.005299743578132708, 0.005636895621769747, 0.006032013691274512, 0.006491702145839364, 0.007023409643056108, None],
                't_TE_R':    [0.0005]*7 + [None],
                't_blade_R': [0.0019275069515591894, 0.0020395300073626607, 0.002174650407702253, 0.0022904090712424882, 0.0024358345376652743, 0.002590844225248941, 0.002758858045024202, None],
                'n_blade_R': [87, 83, 78, 74, 69, 64, 59, None],
                'R_c_R':     [0.02655892943743007, 0.02788279177780649, 0.029467255051191132, 0.03134186372129275, 0.03353877094100647, 0.036094697795777626, 0.03905105977860335, None],
            }
        }

        Turb_OD.set_parameters(
            r_m         = turb_params['r_m'],
            nStages     = turb_params['n_stages'],
            mdot_rated  = turb_params['mdot_rated'],
            DP_rated    = turb_params['DP_rated'],
            N_rot_rated = turb_params['N_rot_rated'],
            damping     = 0.3,
            delta_tip   = 0.0004,
            N_lw        = 0,
            D_lw        = 0,
            e_blade     = 2e-06,
            solve_type  = solve_type,
        )
        
        Turb_OD.set_stage_parameters(
            h_blade_S = turb_params['stator']['h_blade_S'],
            chord_S   = turb_params['stator']['chord_S'],
            xhi_S1    = turb_params['stator']['xhi_S1'],
            xhi_S2    = turb_params['stator']['xhi_S2'],
            pitch_S   = turb_params['stator']['pitch_S'],
            o_S       = turb_params['stator']['o_S'],
            t_TE_S    = turb_params['stator']['t_TE_S'],
            t_blade_S = turb_params['stator']['t_blade_S'],
            n_blade_S = turb_params['stator']['n_blade_S'],
            R_c_S     = turb_params['stator']['R_c_S'],
            h_blade_R = turb_params['rotor']['h_blade_R'],
            chord_R   = turb_params['rotor']['chord_R'],
            xhi_R1    = turb_params['rotor']['xhi_R1'],
            xhi_R2    = turb_params['rotor']['xhi_R2'],
            pitch_R   = turb_params['rotor']['pitch_R'],
            o_R       = turb_params['rotor']['o_R'],
            t_TE_R    = turb_params['rotor']['t_TE_R'],
            t_blade_R = turb_params['rotor']['t_blade_R'],
            n_blade_R = turb_params['rotor']['n_blade_R'],
            R_c_R     = turb_params['rotor']['R_c_R'],
        )

    #%%
    # Map file: folder turbine_map next to this example (created if missing), one file per case study
    MAP_FOLDER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "turbine_map")
    os.makedirs(MAP_FOLDER, exist_ok=True)
    MAP_SAVE_PATH = os.path.join(MAP_FOLDER, f"turb_map_{case_study}{'_inlet' if inlet_map else ''}.parquet")
    
    # -------------------------------------------------------------------------
    # Map generation (optional)
    # -------------------------------------------------------------------------
    if map_generation:
        P_su_levels = T_su_levels = None
        if inlet_map:
            P_su_0, T_su_0 = Turb_OD.inputs['P_su'], Turb_OD.inputs['T_su'] - 273.15
            P_su_levels = P_su_0*np.linspace(1 - P_su_range, 1 + P_su_range, n_P_su)
            T_su_levels = T_su_0*np.linspace(1 - T_su_range, 1 + T_su_range, n_T_su) + 273.15
        df_map = generate_map_processes(
            Turb_OD,
            m_grid      = np.linspace(0.6*Turb_OD.params['mdot_rated'], 1.4*Turb_OD.params['mdot_rated'], n_m),
            N_grid      = np.linspace(0.3*Turb_OD.params['N_rot_rated'], 1.5*Turb_OD.params['N_rot_rated'], n_N),
            max_workers = -2,
            P_su_levels = P_su_levels,
            T_su_levels = T_su_levels,
        )
    
        Turb_OD.save_map_df(MAP_SAVE_PATH, df_map)
        df_reloaded = Turb_OD.load_map_df(MAP_SAVE_PATH)
    
        assert len(df_reloaded) == len(df_map), "Row count mismatch after reload!"
        print(f"[check] DataFrame round-trip OK  ({len(df_reloaded)} rows)")

    # -------------------------------------------------------------------------
    # Figures of the saved map (optional)
    # -------------------------------------------------------------------------
    if map_plots and (map_generation or solve_type == "map"):
        df_map = df_reloaded = Turb_OD.load_map_df(MAP_SAVE_PATH)

        if inlet_map:   # figures below: the level closest to the inlet state of the inputs
            level = lambda c, v: df_map[c] == min(df_map[c].unique(), key=lambda q: abs(q - v))
            df_map = df_map[level("P_su", Turb_OD.inputs['P_su']) & level("T_su", Turb_OD.inputs['T_su'])].reset_index(drop=True)
            df_reloaded = df_map
            Turb_OD.load_map(df_map)

        df_ok = df_reloaded[df_reloaded["converged"] == True].dropna(
            subset=["W_dot", "eta_is", "P_ex_calc"]
        )
    
        N_GRID  = 120
        m_fine  = np.linspace(df_ok["m_dot"].min(), df_ok["m_dot"].max(), N_GRID)
        N_fine  = np.linspace(df_ok["N_rot"].min(), df_ok["N_rot"].max(), N_GRID)
        MM, NN  = np.meshgrid(m_fine, N_fine)
        m_flat  = MM.ravel()
        N_flat  = NN.ravel()
    
        interp   = Turb_OD.map_interpolator
        res      = interp.query_batch(m_flat, N_flat)
    
        # Shaft power and outlet pressure of the interpolated map
        inside = interp.hull_mask(m_flat, N_flat)
        fig, axes = plt.subplots(1, 2, figsize=(14, 5), dpi=150, constrained_layout=True)
        for ax, col, scale, label in ((axes[0], "W_dot", 1e6, "Shaft power [MW]"),
                                      (axes[1], "P_ex_calc", 1e5, "Outlet pressure [bar]")):
            grid = np.where(inside, res[col]/scale, np.nan).reshape(N_GRID, N_GRID)
            cf   = ax.contourf(MM, NN, grid, levels=12, cmap="viridis")
            fig.colorbar(cf, ax=ax, label=label)
            ax.set_xlabel("Mass flow [kg/s]")
            ax.set_ylabel("Speed [rpm]")
        plt.show()

        res_nodes = interp.query_batch(df_ok["m_dot"].to_numpy(), df_ok["N_rot"].to_numpy())
        err_W     = (res_nodes["W_dot"]     - df_ok["W_dot"].to_numpy())    / 1e6
        err_eta   = (res_nodes["eta_is"]    - df_ok["eta_is"].to_numpy())
        err_Pex   = (res_nodes["P_ex_calc"] - df_ok["P_ex_calc"].to_numpy()) / 1e5
    
        print("\n── Interpolation residuals at map nodes ──────────────────────────────")
        print(f"  W_dot    :  max |err| = {np.abs(err_W).max():.4f} MW     RMS = {np.sqrt((err_W**2).mean()):.4f} MW")
        print(f"  eta_is   :  max |err| = {np.abs(err_eta).max():.6f}      RMS = {np.sqrt((err_eta**2).mean()):.6f}")
        print(f"  P_ex_calc:  max |err| = {np.abs(err_Pex).max():.4f} bar  RMS = {np.sqrt((err_Pex**2).mean()):.4f} bar")
        print("──────────────────────────────────────────────────────────────────────")
    
        # 2026-12-23: efficiency on (pressure ratio, speed); was (mass flow, pressure ratio), where the speed lines
        # of a turbine lie on top of each other close to choking (noisy contours)
        map_plot_speed(df_map, design_point=dict(P_su=Turb_OD.inputs['P_su'], P_ex=P_ex_op, N_rot=N_rot_op, m_dot=m_dot_op))
        plt.show()

        plot_power_eta_vs_mdot(df_map)
        plt.show()

        N_lines = np.linspace(interp.N_range[0], interp.N_range[1], 7)

        # Print the actual P_ex range per N slice to quantify degeneracy
        print("\n── P_ex spread per iso-speed slice ───────────────────────────────────")
        for N_target in N_lines:
            mask  = np.abs(df_ok["N_rot"] - N_target) / N_target < 0.05
            sub   = df_ok[mask]
            if len(sub) < 2:
                continue
            dP    = sub["P_ex_calc"].max() - sub["P_ex_calc"].min()
            dm    = sub["m_dot"].max()     - sub["m_dot"].min()
            print(f"  N={N_target:7.1f} rpm  |  ΔP_ex={dP/1e5:6.2f} bar  |  "
                  f"Δm_dot={dm:6.2f} kg/s  |  "
                  f"sensitivity={dP/dm/1e5:.3f} bar/(kg/s)")
        print("──────────────────────────────────────────────────────────────────────")
            
    #%%
    # -------------------------------------------------------------------------
    # Solve
    # -------------------------------------------------------------------------

    if solve_type == "map":
        Turb_OD.load_map_df(MAP_SAVE_PATH)

        if map_mode == "M_N":
            
            Turb_OD.set_inputs(m_dot=m_dot_op, N_rot=N_rot_op)
            Turb_OD.set_parameters(map_mode='M_N')
            Turb_OD.solve()

            print(f"[M_N] m_dot={m_dot_op:.3f} kg/s | N_rot={N_rot_op:.2f} RPM")
            print(f"  → P_ex  = {Turb_OD.P_ex_calc/1e5:.3f} bar")

        elif map_mode == "P_N":
            Turb_OD.set_inputs(P_ex=P_ex_op, N_rot=N_rot_op)
            Turb_OD.set_parameters(map_mode='P_N')
            Turb_OD.solve()

            print(f"[P_N] N_rot={N_rot_op:.2f} RPM | P_ex={P_ex_op/1e5:.3f} bar")
            print(f"  → m_dot = {Turb_OD.inputs['m_dot']:.3f} kg/s")

        elif map_mode == "P_M":
            Turb_OD.set_inputs(m_dot=m_dot_op, P_ex=P_ex_op)
            Turb_OD.set_parameters(map_mode='P_M')
            Turb_OD.solve()

            print(f"[P_M] m_dot={m_dot_op:.3f} kg/s | P_ex={P_ex_op/1e5:.3f} bar")
            print(f"  → N_rot = {Turb_OD.inputs['N_rot']:.2f} RPM")

        if Turb_OD.map_outside or Turb_OD.flow_limit:
            print(f"  outside the map: {Turb_OD.map_outside}, flow limit: {Turb_OD.flow_limit or 'none'}")
        print(f"  W_dot   = {Turb_OD.W_dot/1e6:.3f} MW")
        print(f"  eta_is  = {Turb_OD.eta_is:.4f}")

    else:
        Turb_OD.solve()
        print(f"[mean_line] W_dot={Turb_OD.W_dot/1e6:.3f} MW | eta_is={Turb_OD.eta_is:.4f}")

   
