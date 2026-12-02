import matplotlib.pyplot as plt
from CoolProp.CoolProp import PropsSI
from labothappy.component.heat_exchanger.hex_crossflowfintube_finitevolume import hexFVTFHE

pressure_plot = 1
temperature_plot = 1

"--------- 1) Data ------------------------------------------------------------------------------------------"

"Cyclopentane Su"
ACC = hexFVTFHE()

T_in_air = 15 + 273.15
P_in_air = 101325

rho_in_air = PropsSI('D', 'T',T_in_air, 'P', P_in_air, 'Air')

V_dot = 8 # m^3/s
m_dot_air = V_dot*rho_in_air

# Evaporator Case
ACC.set_inputs(
  
    # First fluid
    fluid_H = "Cyclopentane",
    T_su_H = 65 + 273.15, # K
    P_su_H = 116645.96, # Pa
    # x_su_H = 0.5, # Quality 
    m_dot_H = 0.5, # kg/s

    # Second fluid
    fluid_C = "Air",
    T_su_C = T_in_air, # K
    P_su_C = P_in_air, # Pa
    m_dot_C = m_dot_air, # kg/s  # Make sure to include fluid information
)

"Geometry"

ACC.set_parameters(
    D_f_o = 0.0218694, # m
    f_density = 315, # 1/m
    t_f = 0.00033, # m
    fin_type = 'Square',
    R_f = 0, 
    h = 0.5, # m 
    k_f = 230, # W/(m*K)
    P_V = 0.024765, # m 
    P_H = 0.024765, # m 
    theta = 45, # deg : staggered 
    k_wall = 50, # W/(m*K) 
    L_t = 0.6, # m 
    D_t_o = 0.0102, # m
    n_passes = 1,
    t_t = 0.001, # m
    w = 1, # m
 
    fin_side = 'C', H_DP_ON = True, C_DP_ON = True, n_disc = 100)
 
ACC.solve()

if temperature_plot == 1:
    # Plot the temperature matrix for the tube side
    plt.figure(figsize=(8, 6))  # Optional: set figure size
    plt.pcolor(ACC.T_matrix, shading='auto', cmap='jet')  # Better colormap and shading
    plt.title('Temperature Distribution')
    plt.xlabel('Disc Index')
    plt.ylabel('Row Index')
    plt.colorbar(label='Temperature [°C]')  # or K, depending on your units
    plt.tight_layout()
    plt.show()

if pressure_plot == 1:
    #Plot the pressure drop evolution
    import matplotlib.pyplot as plt
    import numpy as np
    
    # Slice the matrix
    tube_side_mask = np.zeros_like(ACC.P_matrix, dtype=bool)
    bank_side_mask = np.zeros_like(ACC.P_matrix, dtype=bool)
    
    tube_side_mask[1::2, :] = True
    bank_side_mask[0::2, :] = True
    
    tube_side_values = np.ma.masked_where(~tube_side_mask, ACC.P_matrix)
    bank_side_values = np.ma.masked_where(~bank_side_mask, ACC.P_matrix)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(10, 6))
    
    # Plot both matrices
    tube_cmap = ax.imshow(tube_side_values, cmap='viridis', aspect='auto', origin='lower')
    bank_cmap = ax.imshow(bank_side_values, cmap='plasma', aspect='auto', origin='lower')
    
    # Add colorbars
    cbar_tube = plt.colorbar(tube_cmap, ax=ax, orientation='vertical', pad=0.02)
    cbar_tube.set_label('Tube Side Pressure [Pa]')
    
    cbar_bank = plt.colorbar(bank_cmap, ax=ax, orientation='vertical', pad=0.12)
    cbar_bank.set_label('Bank Side Pressure [Pa]')
    
    # Labels
    ax.set_title('Pressure Distribution: Tube Side vs Bank Side')
    ax.set_xlabel('Disc Index')
    ax.set_ylabel('Row Index')
    
    plt.tight_layout()
    plt.show()
    
    ACC.print_setup()
    print("=== Heat Exchanger outlet conditions ===")
    print(f"ex bundle: fluid_bundle = {ACC.B_su.fluid}, T_ex_bundle ={(int(round(ACC.B_ex.T)))}[K], h_ex_bundle={(int(round(ACC.B_ex.h)))}[J/kg-K], p_ex_bundle={(int(round(ACC.B_ex.p)))}[Pa], m_dot_ex_bundle={(int(round(ACC.B_su.m_dot)))}[kg/s]")
    print("======")
    print(f"ex tube: fluid={ACC.T_su.fluid}, T_ex_tube ={(int(round(ACC.T_ex.T)))}[K], h_ex_tube={(int(round(ACC.T_ex.h)))}[J/kg-K], p_ex_tube={(int(round(ACC.T_ex.p)))}[Pa], m_dot_tube={ACC.T_su.m_dot}[kg/s]")
