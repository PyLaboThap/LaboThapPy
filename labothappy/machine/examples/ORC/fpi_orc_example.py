import numpy as np
from CoolProp.CoolProp import PropsSI
import matplotlib.pyplot as plt

from labothappy.machine.circuit_fpi import CircuitFPI
from labothappy.connector.mass_connector import MassConnector

from labothappy.component.expander.expander_semi_empirical import ExpanderSE
from labothappy.component.expander.expander_csteff import ExpanderCstEff

from labothappy.component.heat_exchanger.hex_MB import HexMB
from labothappy.component.heat_exchanger.hex_cstpinch import HexCstPinch
from labothappy.component.heat_exchanger.hex_csteff import HexCstEff

from labothappy.component.pump.pump_curve_similarity import PumpCurveSimilarity
from labothappy.component.pump.pump_csteff import PumpCstEff

# Geometries
from labothappy.toolbox.geometries.heat_exchanger.geometry_plate_hx_swep import PlateGeomSWEP

#%%

def preheated_rec_orc(fluid, CSource, HSource, PREsource, P_high, P_low, m_dot, eta_pp, eta_exp, PP_cd, SC_cd, PP_ev, SH_ev, eff_rec):

    # 1) Instanciate Circuit 
    orc = CircuitFPI(fluid)
    
    # 2) Create components 
    Pump = PumpCstEff()
    Condenser = HexCstPinch()
    Expander = ExpanderCstEff()
    Evaporator = HexCstPinch()
    Recuperator = HexCstEff()
    Preheater = HexCstEff()
    
    # 3) Components parameters
    # Pump
    Pump.set_parameters(eta_is=eta_pp)
    
    # Condenser
    Condenser.set_parameters(**{
        'Pinch': PP_cd,
        'Delta_T_sh_sc': SC_cd,
        'HX_type': 'condenser'
    })
    
    # Evaporator
    Evaporator.set_parameters(**{
        'Pinch': PP_ev,
        'Delta_T_sh_sc': SH_ev,
        'HX_type': 'evaporator'
    })

    # Expander
    Expander.set_parameters(eta_is=eta_exp)

    # Recuperator 
    Recuperator.set_parameters(
        eta=eff_rec)
    
    # Preheater 
    Preheater.set_parameters(
        eta=eff_rec)
    
    # 4) Add and link components
    # Add components to circuit
    orc.add_component(Pump, "Pump")
    orc.add_component(Condenser, "Condenser")
    orc.add_component(Expander, "Expander")
    orc.add_component(Evaporator, "Evaporator")
    orc.add_component(Recuperator, "Recuperator")
    orc.add_component(Preheater, "Preheater")
    
    # Link components
    orc.link_components("Pump", "m-ex", "Recuperator", "m-su_C")
    orc.link_components("Recuperator", "m-ex_C", "Preheater", "m-su_C")
    orc.link_components("Preheater", "m-ex_C", "Evaporator", "m-su_C")
    orc.link_components("Evaporator", "m-ex_C", "Expander", "m-su")
    orc.link_components("Expander", "m-ex", "Recuperator", "m-su_H")
    orc.link_components("Recuperator", "m-ex_H", "Condenser", "m-su_H")
    orc.link_components("Condenser", "m-ex_H", "Pump", "m-su")
    
    # 5) Add sources
    orc.add_source("CD_Water", CSource, orc.components["Condenser"], "m-su_C")
    orc.set_source_properties(T=CSource.T, fluid='Water', P=CSource.p, m_dot = CSource.m_dot, target="CD_Water")
    
    orc.add_source("EV_Water", HSource, orc.components["Evaporator"], "m-su_H")
    orc.set_source_properties(T=HSource.T, fluid='Water', P=HSource.p, m_dot = HSource.m_dot, target="EV_Water")
    
    orc.add_source("PRE_Water", PREsource, orc.components["Preheater"], "m-su_H")
    orc.set_source_properties(T=PREsource.T, fluid='Water', P=PREsource.p, m_dot = PREsource.m_dot, target="PRE_Water")
    
    # 6) Set cycle guesses
    h_pp_guess = PropsSI("H", "T", CSource.T-SC_cd, "P", P_low, fluid)
    
    orc.set_cycle_guess(target="Pump:su", m_dot = m_dot, h=h_pp_guess, p=P_low)
    orc.set_cycle_guess(target="Pump:ex", p=P_high)
        
    orc.set_cycle_guess(target="Expander:su", p=P_high, m_dot = m_dot, SH=SH_ev*2)
    orc.set_cycle_guess(target="Expander:ex", p=P_low)

    # 7) Set residual variables
    orc.set_iteration_variable(
        it_var  = 'Expander:ex-p',
        objective = 'Condenser:ex_H-p',
        obj_type = "Link"
    )
                    
    orc.set_iteration_variable(
        it_var  = 'Pump:ex-p',
        objective = 'Evaporator:ex_C-p',
        obj_type = "Link"
    )
    
    return orc

#%%

def off_design_orc(fluid, CSource, HSource, guesses, inputs, exp_params, evap_SWEP_model, cond_SWEP_model, pump_params):
    
    # 1) Instanciate Circuit 
    orc = CircuitFPI(fluid)

    # 2) Create components 
    Expander = ExpanderSE()
    Condenser = HexMB('BPHE')
    Pump = PumpCurveSimilarity()
    Evaporator = HexMB('BPHE')

    # 3) Set component parameters 
    # Expander
    Expander.set_parameters(**exp_params)

    # Evaporator
    evaporator_geom = PlateGeomSWEP()
    evaporator_geom.set_parameters(evap_SWEP_model)
    
    Evaporator.set_parameters(
        # Set the geometry of the evaporator (BPHE parameters of HexMB)
        # P200THx140 parameters of hex_MB_BPHE_example (Basile, 2026-12-09)
        A_C=17.8, A_H=17.8, h=0.346, l=0.525, l_v=0.450, w=0.243,
        n_p=140, t_p=0.0005, n_ch_C=70, n_ch_H=69,     # t_p: !!! arbitrary
        beta=30*np.pi/180, R_f=0.258/100, k_wall=45,   # beta: !!! arbitrary
        V_H=evaporator_geom.H_V_tot, V_C=evaporator_geom.C_V_tot,
        Flow_Type='CounterFlow', n_disc=10,
    )

    # UD_H_HTC = {'Liquid': 2000,
    #             'Vapor' : 2000,
    #             'Two-Phase' : 10000,
    #             'Vapor-wet' : 10000,
    #             'Dryout' : 10000,
    #             'Transcritical' : 2000}
    
    # UD_C_HTC = {'Liquid': 2000,
    #             'Vapor' : 2000,
    #             'Two-Phase' : 10000,
    #             'Vapor-wet' : 10000,
    #             'Dryout' : 10000,
    #             'Transcritical' : 2000}

    # Evaporator.set_htc(htc_type = 'User-Defined', UD_H_HTC = UD_H_HTC, UD_C_HTC = UD_C_HTC) # 'User-Defined' or 'Correlation'

    Evaporator.set_htc(htc_type="Correlation", Corr_H={"1P": "Water_plate"}, Corr_C={"1P": "Martin", "2P": "Amalfi"}) # 'User-Defined' or 'Correlation' # 28
    Evaporator.set_DP()

    # Condenser
    condenser_geom = PlateGeomSWEP()
    condenser_geom.set_parameters(cond_SWEP_model)

    Condenser.set_parameters(
        # Set the geometry of the condenser (BPHE parameters of HexMB)
        # P200THx140 parameters of hex_MB_BPHE_example (Basile, 2026-12-09)
        A_C=17.8, A_H=17.8, h=0.346, l=0.525, l_v=0.450, w=0.243,
        n_p=140, t_p=0.0005, n_ch_C=70, n_ch_H=69,     # t_p: !!! arbitrary
        beta=30*np.pi/180, R_f=0.258/100, k_wall=45,   # beta: !!! arbitrary
        V_H=condenser_geom.H_V_tot, V_C=condenser_geom.C_V_tot,
        Flow_Type='CounterFlow', n_disc=10,
    )

    # UD_H_HTC = {'Liquid': 2000,
    #             'Vapor' : 2000,
    #             'Two-Phase' : 10000,
    #             'Vapor-wet' : 10000,
    #             'Dryout' : 10000,
    #             'Transcritical' : 2000}
    
    # UD_C_HTC = {'Liquid': 2000,
    #             'Vapor' : 2000,
    #             'Two-Phase' : 10000,
    #             'Vapor-wet' : 10000,
    #             'Dryout' : 10000,
    #             'Transcritical' : 2000}

    # Condenser.set_htc(htc_type = 'User-Defined', UD_H_HTC = UD_H_HTC, UD_C_HTC = UD_C_HTC) # 'User-Defined' or 'Correlation'

    Condenser.set_htc(htc_type="Correlation", Corr_H={"1P": "Martin", "2P": "Shah"}, Corr_C={"1P": "Water_plate"}) # 'User-Defined' or 'Correlation' # 28
    Condenser.set_DP()

    # Pump
    Pump.set_parameters(**pump_params)

    # 4) Add components to circuit
    orc.add_component(Expander, "Expander")
    orc.add_component(Condenser, "Condenser")
    orc.add_component(Pump, "Pump")
    orc.add_component(Evaporator, "Evaporator")

    # 5) Link components
    orc.link_components("Expander", "m-ex", "Condenser", "m-su_H")
    orc.link_components("Condenser", "m-ex_H", "Pump", "m-su")
    orc.link_components("Pump", "m-ex", "Evaporator", "m-su_C")
    orc.link_components("Evaporator", "m-ex_C", "Expander", "m-su")
    
    # 6) Add fluid sources
    orc.add_source("CD_Water", CSource, orc.components["Condenser"], "m-su_C")
    orc.set_source_properties(T=CSource.T, fluid=CSource.fluid, P=CSource.p, m_dot = CSource.m_dot, target="CD_Water")
    orc.add_source("EV_Water", HSource, orc.components["Evaporator"], "m-su_H")
    orc.set_source_properties(T=HSource.T, fluid=HSource.fluid, P=HSource.p, m_dot = HSource.m_dot, target="EV_Water")
        
    # 7) Set inputs and guesses
    P_low = guesses["P_low"]
    
    SC_cd = inputs["SC_cd"]
    T_amb = inputs["T_amb"]
    N_exp = inputs["N_exp"]
    N_pp = inputs["N_pp"]
    m_dot_guess = guesses["m_dot"]
    
    T_sat_LP_guess = PropsSI("T", "P", P_low, "Q", 0.5, fluid)

    h_SC_guess = PropsSI("H", "P", P_low, "T", T_sat_LP_guess - SC_cd, fluid)

    # Rotational speeds of the pump and of the expander are INPUTS (fixed properties), 2026-12-09.
    # Before: pump and expander in 'P_M' mode (m_dot imposed, both speeds computed) and the high pressure
    # was never updated (it stayed at its guess). Now:
    #   - pump 'M_N'     : (P_su, h_su, m_dot, N_pp)        -> P_ex = high pressure (head curve)
    #   - expander 'P_N' : (P_su, h_su, P_ex, N_exp, T_amb) -> m_dot (swallowing capacity)
    # The flow rate (guess at the pump inlet) is updated by substitution with the expander flow rate,
    # the high pressure is the pump outlet, the low pressure is the iteration variable on the subcooling.
    orc.set_fixed_properties(target="Pump:W", N_rot = N_pp)
    orc.set_fixed_properties(target="Expander:W", N_rot = N_exp)

    orc.set_cycle_guess(target="Pump:su", m_dot = m_dot_guess, h=h_SC_guess, p=P_low)

    orc.set_cycle_guess(target="Expander:Q_amb", T_amb=T_amb)
    orc.set_cycle_guess(target="Expander:ex",    p=P_low)

    orc.set_iteration_variable(
        it_var  = 'Expander:ex-p',
        objective = 'Pump:su-SC',
        target_value = SC_cd,
        obj_type = "Target_val",
        damping_factor = inputs['damping_factor_SC'],
    )
    
    return orc

#%%

if __name__ == "__main__":
    
    study_case = "off_design"
    
    if study_case == "off_design":
        
        fluid = 'R1233zd(E)'
        
        "Component parameters"
        
        # Expander
        exp_params = { 
            'AU_amb'      : 9.3, 
            'AU_su_n'     : 4.75, 
            'AU_ex_n'     : 17.7, 
            'd_su1'       : 6.48e-3, 
            'm_dot_n'     : 0.1, 
            'A_leak'      : 9.99e-06, 
            'W_dot_loss_0': 2.37e+1 , 
            'alpha'       : 1.16e-1, 
            'C_loss'      : 1.13, 
            'rv_in'       : 1.7, 
            'V_s'         : 3*0.0000712, 
            'mode'        :'P_N',   # N_rot and P_ex given, m_dot computed (before 2026-12-09: 'P_M')
            'T_amb'       : 293, 
            } 
        
        # Evaporator 
        evap_SWEP_model = "P200THx140/1P_Evaporator"
        
        # Condenser 
        cond_SWEP_model = "P200THx140/1P_Condenser"
        
        # Pump 
        pump_params = { 
            'V_dot_curve'   : np.array([20, 30, 40, 50, 60, 70, 80]),   # m3/h 
            'Delta_H_curve' : np.array([57, 55, 52, 49, 45, 42, 36]),  # m (head falls with flow) 
            'eta_is_curve'  : np.array([0.45, 0.59, 0.69, 0.75, 0.79, 0.79, 0.75]),  # eff peaks near mid-flow 
            'NPSH_r_curve'  : np.array([1.1, 1.1, 1.4, 1.8, 2, 3, 4.7]),  # m, increases again near max flow 
            'N_rot_rated'   : 2900, # RPM 
            'mode'          : "M_N"  # N_rot and m_dot given, P_ex computed (before 2026-12-09: "P_M")
            } 
        
        "Sources" 
        CSource = MassConnector('Water') 
        CSource.set_properties(fluid = 'Water', T = 10 + 273.15, p = 2e5, m_dot = 2) 
    
        HSource = MassConnector('Water') 
        HSource.set_properties(fluid = 'Water', T = 70+273.15, p = 2e5, m_dot = 3) 
        
        "Cycle inputs & guesses"
        inputs = { 
            'SC_cd'     : 7,  # K 
            'N_exp'     : 6000, # RPM 
            'N_pp'      : 1700, # RPM (pump speed, input since 2026-12-09; former m_dot_ref = 0.45 kg/s
                                #      gave N_pp = 1684 rpm)
            'T_amb'     : 293, # K 
            'damping_factor_SC' : 0.1,
            } 
        
        guesses = {
            # P_low: with N_pp imposed, P_high = P_low + pump head. A too high P_low guess (CSource.T+20:
            # 1.55 bar instead of 1.22) gives a P_high at which the expander swallows more than the
            # evaporator can vaporise: the expander floods and the flow rate runs away (no convergence)
            'P_low'  : PropsSI("P", "T", CSource.T+12, "Q", 0, fluid),
            'm_dot'  : 0.45, # kg/s, guess only (computed by the expander)
            # P_high: no longer a guess (pump outlet)
        }
        
        orc = off_design_orc(fluid = fluid, CSource = CSource, HSource = HSource, guesses = guesses, inputs = inputs, exp_params=exp_params, evap_SWEP_model = evap_SWEP_model, cond_SWEP_model = cond_SWEP_model, pump_params=pump_params)
        orc.solve(method="wegstein", max_iter=100, root_tol = 1e-5, tol=1e-4)

        # With the pump speed imposed, a too high N_pp (e.g. 1900 rpm here) has no superheated solution: the
        # expander floods (two-phase inlet) and the loop ends at a non-physical state (very high flow rate)
        expander_su = orc.components["Expander"].model.su
        if expander_su.SH is None or expander_su.SH <= 0:
            print("WARNING: expander inlet not superheated (flooded expander): lower the pump speed N_pp.")
        
        orc.plot_cycle_Ts()
    
    elif study_case == "Zorlu":
        
        fluid = "Cyclopentane"
        
        # Hot Source
        T_HS = 141+273.15 # K
        p_HS = 10e5 # bar
        fluid_HS = 'Water'
        m_dot_HS = 10000 # kg/s : emulates PCM
    
        # Cold Source
        T_CS = 24 + 273.15
        fluid_CS = 'Water'
        p_CS = 3e5
        m_dot_CS = 900
    
        # Preheater Source
        T_PRE = 113.1 + 273.15
        fluid_PRE = 'Water'
        p_PRE = 2e5
        m_dot_PRE = 60
    
        # Pressure Guesses
        P_high = PropsSI('P', 'T', T_HS, 'Q', 0.5, fluid)
        P_low  = PropsSI('P', 'T', T_CS, 'Q', 0.5, fluid)
        
        m_dot = 34.51      

        HSource = MassConnector()
        HSource.set_properties(fluid = 'Water', T = T_HS, p = p_HS, m_dot = m_dot_HS)
        
        CSource = MassConnector()
        CSource.set_properties(fluid = fluid_CS, T = T_CS, p = p_CS, m_dot = m_dot_CS)
        
        PREsource = MassConnector('Water')
        PREsource.set_properties(fluid = fluid_CS, T = T_CS, p = p_CS, m_dot = m_dot_CS)

        orc = preheated_rec_orc(fluid=fluid, HSource=HSource, CSource=CSource, PREsource = PREsource, P_high=P_high, P_low=P_low, m_dot=m_dot, eta_pp=0.7, eta_exp=0.8, PP_cd = 5, SC_cd = 3, PP_ev = 5, SH_ev = 3, eff_rec = 0.8)
        orc.solve(method="wegstein")
        
        orc.plot_cycle_Ts()
