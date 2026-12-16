# -*- coding: utf-8 -*-
"""
Created on Wed May  8 09:38:42 2024

@author: Basile & Sam
"""
# External Toolbox
import warnings

import numpy as np
from scipy.optimize import fsolve
import CoolProp.CoolProp as CP

# Connectors
from labothappy.connector.mass_connector import MassConnector
from labothappy.connector.heat_connector import HeatConnector

# Global correlation dispatchers (same entry points as hex_MB): heat exchanger type 'TFHE',
# side 'fin' (bank of finned tubes) or 'tube' (inside the tubes)
from labothappy.correlations.convection.heat_transfer_coefficient_dispatch import (
    heat_transfer_coefficient, choose_htc_correlation)
from labothappy.correlations.pressure_drop.pressure_drop_dispatch import (
    cell_pressure_drop, choose_dp_correlation)
from labothappy.correlations.pressure_drop.local_losses.ports import port_pressure_drop

# Minimum free flow area and face area of the bank (same definitions as hex_MB / hex_geometry)
from labothappy.toolbox.heat_exchangers.hex_MB_charge_sensitive.hex_geometry import TFHEGeometry

# Correlation names of the former pressure_drop/pipe_DP.py -> names of friction/pipe_DP.py
OLD_CORRELATION_NAMES = {
    'Swamee-Jain': 'Swamee_Jain',
    'Cheng-CO2': 'Cheng_CO2',
}

# Parameter holding the correlation name of each (side, quantity, flow state)
CORRELATION_PARAMETERS = {
    ('fin', 'htc', 'SP'): 'HTC_fin_correlation',
    ('fin', 'htc', 'EVAP'): 'HTC_fin_correlation',
    ('fin', 'htc', 'COND'): 'HTC_fin_correlation',
    ('fin', 'dp', 'SP'): 'DP_fin_correlation',
    ('fin', 'dp', 'EVAP'): 'DP_fin_correlation',
    ('fin', 'dp', 'COND'): 'DP_fin_correlation',
    ('tube', 'htc', 'SP'): 'HTC_1phase_correlation',
    ('tube', 'htc', 'EVAP'): 'HTC_evap_correlation',
    ('tube', 'htc', 'COND'): 'HTC_cond_correlation',
    ('tube', 'dp', 'SP'): 'DP_1phase_correlation',
    ('tube', 'dp', 'EVAP'): 'DP_2phase_correlation',
    ('tube', 'dp', 'COND'): 'DP_2phase_correlation',
}

# Phase related import
from labothappy.correlations.properties.two_phase import compute_two_phase_density


# Component base frame
from labothappy.component.base_component import BaseComponent

class hexFVTFHE(BaseComponent):
    """
    Component: Cross-Flow Tube-and-Fins Heat Exchanger (Hex)

    Model: Discretized Cross-Flow Heat Exchanger with Fin Efficiency and Pressure Drop

    **Description**:

        This model simulates a cross-flow heat exchanger with tube-and-fins geometry, suitable for systems where one fluid flows through tubes and the other over an external finned surface. The model uses detailed correlations for heat transfer coefficients and pressure drops, accounting for phase change phenomena (condensation and evaporation). It is designed for steady-state, on-design simulations.
        The model uses a finite volume discretization to take into consideration the fluid properties evolution accross the heat exchanger.

    **Assumptions**:

        - Steady-state operation.
        - Uniform flow distribution across tubes and fins.
        - Correlations from the global dispatchers of the library (as hex_MB): heat exchanger type
          'TFHE', side 'fin' (bank of finned tubes) and side 'tube' (inside the tubes).
        - Two-phase flow effects are considered where applicable.
        - Fluid properties are retrieved from CoolProp.

    **Connectors**:

        su_H (MassConnector): Mass connector for the hot-side supply (tube or fin side depending on configuration).
        su_C (MassConnector): Mass connector for the cold-side supply (tube or fin side depending on configuration).

        ex_H (MassConnector): Mass connector for the hot-side exhaust.
        ex_C (MassConnector): Mass connector for the cold-side exhaust.

        Q (HeatConnector): Heat connection (not actively used in current implementation).

    **Parameters**:

        H_DP_ON (bool): Flag to enable pressure drop calculation on hot side.
        C_DP_ON (bool): Flag to enable pressure drop calculation on cold side.
        n_disc (int): Number of discretization segments along the heat exchanger length.
        fin_side (str): Specifies which side has fins ('H' for hot side, 'C' for cold side).

        Optional Correlation Choices (global dispatchers heat_transfer_coefficient /
        pressure_drop, HTX_Type 'TFHE'). Parameter absent, None or 'auto': AUTOMATIC choice
        (choose_htc_correlation / choose_dp_correlation: every registered correlation is tried and
        ranked), made ONCE per side, quantity and flow state, at the first cell met in that flow
        state, then kept for every cell. A name given here is used as it is.

            HTC_fin_correlation (str): fin side (e.g. 'Pismennyi', routed on Fin_type,
            'Briggs_Young', 'ESDU_high_fin', 'Ganguli_VDI', 'Wang_plain_fin').

            DP_fin_correlation (str): fin side friction (e.g. 'Pismennyi', 'ESDU_high_fin',
            'Wang_plain_fin').

            HTC_1phase_correlation, HTC_cond_correlation, HTC_evap_correlation (str): tube side
            (pipe correlations, e.g. 'Gnielinski', 'Dobson_Chato', 'VDI').

            DP_1phase_correlation (str): tube side single-phase friction (e.g. 'Churchill',
            'Swamee_Jain', 'Haaland'; the former names 'Swamee-Jain', 'Cheng-CO2' are accepted).

            DP_2phase_correlation (str): tube side two-phase friction (e.g. 'MSH', 'Friedel').

        The correlations used are recorded in self.correlations
        ({'fin SP htc': name, 'tube COND dp': name, ...}).

        Optional Pressure Drop Parameters:

            A_duct (float): area of the gas duct upstream and downstream of the bank [m2]. Used
            for the inlet / outlet nozzle terms of the fin side (local_losses/ports.py,
            TFHE_air_nozzle_DP). Absent: 0, with a warning.

            dz_bank (float): elevation change of the fin-side fluid across the whole bank [m]
            (> 0 upward). Default 0 (gravity term 0).

            dz_tube (float): elevation change of the tube-side fluid along one tube [m]
            (> 0 upward). Default 0.

            void_fraction_model (str): void fraction of the two-phase momentum and gravity terms.
            Default 'Homogeneous'.

            PR, P (float, optional): pitch ratio [-] and pitch [m], needed only for fin_type =
            'Annular' (Pis'mennyi annular without P_V / P_H: S1 = S2 = PR * D_t_o).
            (former names pitch_ratio, pitch)

            roughness (float, optional): Tube absolute roughness K [m], used by
            the roughness-aware single-phase correlations. Default: 0.0 (smooth). (former Tube_roughness)

            n_passes (int, optional): number of tube passes. Default 1. (former Tube_pass)

            Wall and fouling resistances (added in series to the two film resistances of each cell):

            k_wall (float, optional): tube wall conductivity [W/(m*K)] (former Tube_cond).
            Absent or 0: no wall resistance. Cylindrical wall of one tube over the cell length
            L_t / n_disc:
            R_wall = ln(D_t_o / D_t_i) / (2 pi k_wall L_t / n_disc) [K/W] (same formula as hex_MB,
            hex_geometry.wall_resistance, TFHE).

            R_f_T (float, optional): fouling resistance inside the tubes [m2*K/W], referred to the
            inner tube area A_in_tot (R = R_f_T / A_in of the cell). Default 0.
            R_f (float, optional): former single fouling value (former fouling): used as R_f_T when
            R_f_T is not given.

            R_f_F (float, optional): fouling resistance on the fin side [m2*K/W], referred to the
            total outer (finned) area A_finned (R = R_f_F / A_out of the cell, fin efficiency not
            applied to the fouling layer). Default 0.

            UA of one tube in one cell:
            UA = 1 / (1/(alpha_t A_in) + R_f_T/A_in + R_wall + R_f_F/A_out + 1/(alpha_b A_out)),
            A_in = inner tube area of the cell (A_in_tot / (n_t n_disc)),
            A_out = finned outer area of the cell (A_finned / (n_t n_disc)).

        Geometry Parameters (names of hex_MB / hex_geometry TFHE, 2026-12-02; former names in brackets):

            D_f_o : Fin diameter (annular) or side of the square fin [m] (Fin_OD)

            f_density : Fin density per m [1/m] (Fin_per_m)

            t_f : Fin thickness [m] (Fin_t)

            fin_type : 'Annular' or 'Square' (Fin_type)

            h : Bundle height [m]

            k_f : Fin thermal conductivity [W/(m*K)] (k_fin)

            P_V : Vertical (transverse) pitch [m] (pitch_V)

            P_H : Horizontal (longitudinal) pitch [m] (pitch_H)

            theta : Tube layout [deg]: 0 or 90 in-line, 30, 45 or 60 staggered (tube_arrang 'Inline' /
                    'Staggered')

            L_t : Tube length [m] (Tube_L)

            D_t_o : Tube outer diameter [m] (Tube_OD)

            t_t : Tube thickness [m] (Tube_t)

            w : Bundle width [m]

            fin_side : Fin side 'H' or 'C' (Fin_Side)

        Computed by the model: n_t (number of tubes, former params['n_tubes']), n_rows, A_flow, A_unfinned,
        A_finned, A_in_tot, B_V_tot, T_V_tot. And self.R_wall_cell, self.R_fouling_cell [K/W]
        (one tube, one cell).

    **Inputs**:

        fluid_H (str): Hot-side fluid.

        h_su_H (float): Hot-side inlet specific enthalpy [J/kg].

        P_su_H (float): Hot-side inlet pressure [Pa].

        m_dot_H (float): Hot-side mass flow rate [kg/s].

        fluid_C (str): Cold-side fluid.

        h_su_C (float): Cold-side inlet specific enthalpy [J/kg].

        P_su_C (float): Cold-side inlet pressure [Pa].

        m_dot_C (float): Cold-side mass flow rate [kg/s].

    **Outputs**:

        h_ex_C: Cold exhaust side enthalpy. [J/kg]

        P_ex_C: Cold exhaust side pressure. [Pa]

        h_ex_H: Hot exhaust side enthalpy. [J/kg]

        P_ex_H: Hot exhaust side pressure. [Pa]

        Q_dot: Heat Exchanger's heat duty. [W]

        M_tube: Total mass inventory in the tube-side [kg].

        M_bank: Total mass inventory in the fin-side (bundle side) [kg].

        T_matrix, H_matrix, P_matrix, x_matrix: Discretized distributions of temperature, enthalpy, pressure, and vapor quality within the heat exchanger.
        Rows 0, 2, 4... = bank fluid, rows 1, 3, ... = tube fluid; columns 0 ... n_disc - 1 = cells along the
        tubes; column n_disc = tube OUTLET states only (NaN in the bank rows). Q_dot and the bank outlet use
        the n_disc cells.

        DP_detail: {'fin': {...}, 'tube': {...}} pressure drop terms [Pa] 'friction',
        'momentum', 'gravity', 'ports': fin side = mean over the columns of the sums over the
        rows (ports: inlet + outlet nozzles, once); tube side = mean over the tubes of the sums
        along one tube (no header model: ports 0).

        correlations: correlation used for each side, flow state and quantity.

    """

    def __init__(self):
        """
        su : Supply - 'H' : hot
                    - 'C' : cold

        ex : Exhaust - 'H' : hot
                     - 'C' : cold

        Q_dot : Heat connection to the ambient

        HTX_Type : Type of HTX - Plate
                               - Shell and Tube
                               - Tube and Fins
        """

        super().__init__()

        self.su_H = MassConnector()
        self.su_C = MassConnector()

        self.ex_H = MassConnector()
        self.ex_C = MassConnector() # Mass_connector

        self.Q = HeatConnector()
        self.debug = 0
        self._warning_types_shown = set()   # (category, file, line) already shown by solve()

    #%%

    def get_required_inputs(self): # Used in check_calculable to see if all of the required inputs are set
        """
        Hot side required inputs :

            - T_su_H or h_su_H : Hot supply temperature or enthalpy
            - P_su_H          : Hot supply pressure
            - Fluid_H     : Hot supply fluid
            - m_dot_H      : Hot supply flow rate

        Cold side required inputs :

            - T_su_C or h_su_C  : Cold supply temperature or enthalpy
            - P_su_C          : Cold supply pressure
            - Fluid_C      : Cold supply fluid
            - m_dot_C      : Cold supply flow rate
        """
        self.sync_inputs()
        # Return a list of required inputs
        return['P_su_H', 'T_su_H', 'm_dot_H', 'fluid_H', 'P_su_C', 'T_su_C', 'm_dot_C', 'fluid_C']

#%%

    def get_required_parameters(self):
        """
        General Parameters :

            - htc_type  : Heat Transfer coefficient type ('User-Defined' or 'Correlation')
            - H_DP_ON   : Hot side pressure drop considered or not
            - C_DP_ON   : Cold side pressure drop considered or not
            - n_disc    : number of discretizations

        Geometry Parameters depend on specific geometry python files.

        """

        general_parameters = ['H_DP_ON', 'C_DP_ON','n_disc']

        geometry_parameters = ['D_f_o', 'f_density', 't_f', 'fin_type',
                               'h', 'k_f', 'P_V', 'P_H', 'theta',
                               'L_t', 'D_t_o', 't_t', 'w', 'fin_side']

        return general_parameters + geometry_parameters

#%%
    def set_debug(self):
        self.debug = 1
        return

    def compute_detailed_geom(self):

        # Computation - n_tubes - n_row
        n_row_1 = np.floor(self.params['h']/self.params['P_V'])
        n_col = np.floor(self.params['w']/self.params['P_H'])

        # tube layout (hex_geometry convention): theta = 0 or 90 deg in-line, 30, 45 or 60 deg staggered
        if self.params['theta'] in (0, 90):
            n_row = n_row_1
            self.params['n_t'] = n_col*n_row
        elif self.params['theta'] in (30, 45, 60):
            if np.mod(int(n_col),2) == 0:
                n_row = (2*n_row_1 - 1)/2
                self.params['n_t'] = n_col*n_row
            else:
                n_row = (np.ceil(n_col/2)*n_row_1 + np.floor(n_col/2)*(n_row_1-1))/n_col
                self.params['n_t'] = np.floor(n_col*n_row)
        else:
            print("theta (tube layout) shall be 0 or 90 (in-line), 30, 45 or 60 (staggered).")

        # n_rows
        self.params['n_rows'] = int(np.ceil(n_row))

        # A_flow
        self.params['A_flow'] = self.params['L_t']*self.params['h']

        # Heat Transfer Area
        N_fins = self.params['L_t']*self.params['f_density'] - 1
        self.params['A_unfinned'] = 2*np.pi*(self.params['D_t_o']/2)*self.params['n_t']*self.params['L_t']

        A_out_tube = 2*np.pi*(self.params['D_t_o']/2)*self.params['n_t']*(self.params['L_t']- N_fins*self.params['t_f'])
        A_out_fin = 2*np.pi*(self.params['D_f_o']/2)*self.params['t_f']*N_fins*self.params['n_t']
        A_out_plate_fin = 2*np.pi*((self.params['D_f_o']/2)**2 - (self.params['D_t_o']/2)**2)*N_fins*self.params['n_t']

        self.params['A_finned'] = A_out_tube + A_out_fin + A_out_plate_fin

        self.params['A_in_tot'] = self.params['L_t']*self.params['n_t']*2*np.pi*(self.params['D_t_o']/2 - self.params['t_t'])

        # B_V_tot and T_V_tot computation

        self.params['B_V_tot'] = self.params['L_t']*self.params['w']*self.params['h']
        # T_V_tot: inner volume of all the tubes [m3] (before 2026-12-09: A_in_tot*L_t, an area times
        # a length = not a volume)
        D_t_i = self.params['D_t_o'] - 2*self.params['t_t']
        self.params['T_V_tot'] = self.params['n_t']*self.params['L_t']*np.pi*D_t_i**2/4

        # Wall conduction and fouling resistances of ONE tube in ONE cell [K/W], added in series to
        # the film resistances in compute_cell
        n_cells_tot = self.params['n_t']*self.params['n_disc']
        L_cell = self.params['L_t']/self.params['n_disc']
        D_t_i = self.params['D_t_o'] - 2*self.params['t_t']
        A_in_cell = self.params['A_in_tot']/n_cells_tot
        A_out_cell = self.params['A_finned']/n_cells_tot

        # Tube wall: cylindrical conduction (as hex_geometry.wall_resistance for TFHE)
        k_wall = self.params.get('k_wall')
        if k_wall:
            self.R_wall_cell = np.log(self.params['D_t_o']/D_t_i)/(2*np.pi*k_wall*L_cell)
        else:
            self.R_wall_cell = 0.0

        # Fouling: tube side on the inner area, fin side on the finned outer area
        R_f_T = self.params.get('R_f_T')
        if R_f_T is None:
            R_f_T = self.params.get('R_f')          # former single fouling value
        if R_f_T is None:
            R_f_T = 0.0
        R_f_F = self.params.get('R_f_F')
        if R_f_F is None:
            R_f_F = 0.0
        self.R_fouling_cell = R_f_T/A_in_cell + R_f_F/A_out_cell

        # Geometry in the names of the correlation banks (names of hex_geometry, TFHE type)
        self.geom_corr = {
            'fin_type': self.params['fin_type'],
            'D_t_o': self.params['D_t_o'],
            't_t': self.params['t_t'],
            'D_t_i': self.params['D_t_o'] - 2*self.params['t_t'],
            'L_t': self.params['L_t'],
            'D_f_o': self.params['D_f_o'],
            't_f': self.params['t_f'],
            'f_density': self.params['f_density'],
            'k_f': self.params['k_f'],
            'n_t': self.params['n_t'],
            'n_rows': self.params['n_rows'],
            'n_passes': self.params.get('n_passes', 1),
            'w': self.params['w'],
            'P_V': self.params['P_V'],
            'P_H': self.params['P_H'],
            'K': self.params.get('roughness', 0.0),
        }
        if 'PR' in self.params:     # annular fins only
            self.geom_corr['PR'] = self.params['PR']
        if 'P' in self.params:           # annular fins only
            self.geom_corr['P'] = self.params['P']

        # Tube layout for the minimum free flow area of the bank (hex_geometry convention:
        # theta 30 / 45 / 60 = staggered, 0 / 90 = in-line)
        self.geom_corr['theta'] = self.params['theta']
        self.geom_corr['finned'] = 1

        # Minimum free flow area and face area of ONE bank (hex_geometry definitions):
        # mass flux of the fin side and Kays & London momentum factor (1 + sigma^2)/2
        A_min, A_face = TFHEGeometry._bank_flow_areas(self.geom_corr)

        # Fin side (bank of finned tubes): geometry of the global dispatchers
        self.geom_fin = dict(self.geom_corr)
        self.geom_fin['HTX_Type'] = 'TFHE'
        self.geom_fin['side'] = 'fin'
        self.geom_fin['A_min'] = A_min
        self.geom_fin['A_face'] = A_face
        self.geom_fin['A'] = self.params['A_finned']
        if 'A_duct' in self.params:
            self.geom_fin['A_duct'] = self.params['A_duct']

        # Tube side: one tube, full tube length L (cell_pressure_drop scales by the cell fraction)
        self.geom_tube = dict(self.geom_corr)
        self.geom_tube['HTX_Type'] = 'TFHE'
        self.geom_tube['side'] = 'tube'
        self.geom_tube['Dh'] = self.geom_corr['D_t_i']
        self.geom_tube['L'] = self.params['L_t']
        self.geom_tube['A'] = self.params['A_in_tot']

        return

    #%% CORRELATIONS (global dispatchers, as hex_MB)

    @staticmethod
    def _phase(AS):
        """Phase of a cell for the dispatchers: 'liquid', 'vapor', 'two-phase' or 'transcritical'
        (AS set at the state of the cell)."""
        # Incompressible fluid (CoolProp INCOMP backend, no phase() function): always liquid
        if AS.backend_name() == 'IncompressibleBackend':
            return 'liquid'
        index = AS.phase()
        if index == CP.iphase_twophase:
            return 'two-phase'
        if index == CP.iphase_liquid:
            return 'liquid'
        if index in (CP.iphase_supercritical, CP.iphase_supercritical_liquid):
            return 'transcritical'
        return 'vapor'                 # gas, supercritical gas (air at ambient conditions)

    def _cond_dict(self, side, AS, h, p, T_wall, phase, m_dot_side, G, q):
        """Condition dictionary of a cell for the global dispatchers (same keys as hex_MB._cond_dict).
        side : 'fin' or 'tube'. AS set at (h, p) of the cell. m_dot_side : flow rate of the WHOLE side
        [kg/s]. G : mass flux [kg/m2/s] (fin side: m_dot / A_min; tube side: one tube).
        q : heat flux [W/m2] (estimate, see compute_cell)."""
        if side == 'fin':
            side_name = self.params['fin_side']
        elif self.params['fin_side'] == 'H':
            side_name = 'C'
        else:
            side_name = 'H'

        # Flow state: the hot side gives heat (COND when two-phase), the cold side receives it (EVAP)
        if phase == 'two-phase':
            if side_name == 'H':
                flow_state = 'COND'
            else:
                flow_state = 'EVAP'
        else:
            flow_state = 'SP'

        if phase == 'two-phase':
            x = AS.Q()
        else:
            x = np.nan

        # Fluid name: the INCOMP backend has no fluid_names() function; for an incompressible
        # fluid, the name of the inlet connector of the side is used ('INCOMP::Name')
        if AS.backend_name() == 'IncompressibleBackend':
            if side == 'fin':
                fluid_name = self.B_su.fluid
            else:
                fluid_name = self.T_su.fluid
        else:
            fluid_name = AS.fluid_names()[0]

        d = {'side': side, 'phase': phase, 'flow_state': flow_state,
             'fluid': fluid_name,'m_dot': m_dot_side, 'G': G,
             'p': p, 'h': h, 'T': AS.T(), 'x': x, 'q': q,
             'T_wall': T_wall, 'T_w': T_wall, 'heating': side_name == 'C',
             'h_in': h, 'h_out': h}

        if phase == 'two-phase':
            # surface tension of the saturated fluid at the cell pressure (when CoolProp has it)
            try:
                AS_sat = CP.AbstractState('HEOS', d['fluid'])
                AS_sat.update(CP.PQ_INPUTS, p, 0.5)
                d['sigma'] = AS_sat.surface_tension()
            except Exception:
                pass
        else:
            # bulk properties of a single-phase cell
            d['mu'] = AS.viscosity()
            d['k'] = AS.conductivity()
            d['cp'] = AS.cpmass()
            d['Pr'] = d['mu'] * d['cp'] / d['k']
            d['rho'] = AS.rhomass()
            d['D'] = d['rho']
            if phase in ('liquid', 'transcritical'):
                # viscosity at the wall temperature (Sieder-Tate type corrections)
                try:
                    AS.update(CP.PT_INPUTS, p, T_wall)
                    d['mu_w'] = AS.viscosity()
                except ValueError:
                    d['mu_w'] = d['mu']
                AS.update(CP.HmassP_INPUTS, h, p)
        return d

    def _correlation(self, side, kind, AS, geom, cond):
        """Name of the correlation of a side ('fin' / 'tube') and a quantity ('htc' / 'dp') for the
        flow state of cond: the name given in the parameters (CORRELATION_PARAMETERS), or the
        AUTOMATIC choice (absent / None / 'auto'), made once per (side, quantity, flow state) at the
        first cell met in that flow state and kept for the next cells. AS set at the cell state."""
        flow_state = cond['flow_state']
        key = (side, kind, flow_state)
        if key in self._chosen:
            return self._chosen[key]

        name = self.params.get(CORRELATION_PARAMETERS[key])
        name = OLD_CORRELATION_NAMES.get(name, name)
        if name in (None, 'auto'):
            h, p = AS.hmass(), AS.p()
            if kind == 'htc':
                name = choose_htc_correlation(AS, geom, cond)
            else:
                name = choose_dp_correlation(AS, geom, cond)
            AS.update(CP.HmassP_INPUTS, h, p)

        self._chosen[key] = name
        self.correlations[f"{side} {flow_state} {kind}"] = name
        return name

    def compute_cell(self, T_b_in, p_b_in, h_b_in, m_dot_b_in_all, T_t_in, p_t_in, h_t_in, m_dot_1_tube_in, j,
                     i_row=None):

        """
        T_b_in, p_b_in, h_b_in: Inlet state of the bundle side (fin side).
        T_t_in, p_t_in, h_t_in: Inlet state of the tube side.
        m_dot_b_in_all: Total bundle-side mass flow.
        m_dot_1_tube_in: Flow rate in one tube.
        j: index for discretization segment.
        i_row: index of the tube row (0 = first row met by the bank fluid); the pressure drop terms
               of the cell are stored at [i_row, j] when given.
        """

        if self.debug:
            print("-----------------")
            print("h_b_in",h_b_in)
            print("h_t_in",h_t_in)
            print("p_b_in",p_b_in)
            print("p_t_in",p_t_in)
            print("T_b_in",T_b_in)
            print("T_t_in",T_t_in)
            print("-----")

        "1) Heat Transfer Coefficients"

        T_wall = (T_b_in + T_t_in)/2

        # Initialize AbstractStates: same backend as the inlet connector of each side.
        # Incompressible fluid ('INCOMP::Name'): INCOMP backend with the short name 'Name'.
        if self.B_su.AS.backend_name() == 'IncompressibleBackend':
            AS_b = CP.AbstractState("INCOMP", self.B_su.fluid.split('::')[-1])
        else:
            AS_b = CP.AbstractState("HEOS", self.B_su.fluid)
        AS_b.update(CP.HmassP_INPUTS, h_b_in, p_b_in)

        if self.T_su.AS.backend_name() == 'IncompressibleBackend':
            AS_t = CP.AbstractState("INCOMP", self.T_su.fluid.split('::')[-1])
        else:
            AS_t = CP.AbstractState("HEOS", self.T_su.fluid)
        AS_t.update(CP.HmassP_INPUTS, h_t_in, p_t_in)

        # Areas and flow rates of ONE tube in ONE cell
        n_cells_tot = self.params['n_t']*self.params['n_disc']
        A_out_1_tube = self.params['A_finned']/n_cells_tot
        # inner tube area of the cell (tube-side film, tube fouling, heat flux); before
        # 2026-12-09 the film used A_unfinned (OUTER bare tube area)
        A_in_1_tube = self.params['A_in_tot']/n_cells_tot
        A_in_cell_q = A_in_1_tube                                   # inner area for the heat flux
        A_in_one_tube = (np.pi/4)*(self.params['D_t_o'] - 2*self.params['t_t'])**2  # flow section
        G_1t = m_dot_1_tube_in/A_in_one_tube
        # wall conduction + fouling of the cell [K/W] (compute_detailed_geom)
        R_extra = self.R_wall_cell + self.R_fouling_cell
        G_b = m_dot_b_in_all/self.geom_fin['A_min']
        m_dot_b_in = m_dot_b_in_all/(self.params['n_disc']*(self.params['n_t']/self.params['n_rows']))
        m_dot_t_in = m_dot_1_tube_in

        # Largest heat rate the tube fluid of the cell can take or give (second law): from its inlet
        # state to the bank inlet temperature at the same pressure [W]. Limits Q when the tube fluid
        # is two-phase (infinite capacity rate), e.g. when the evaporation ends inside the cell.
        # (same backend as AS_t; an incompressible fluid outside its temperature range raises
        #  ValueError: no limit then)
        if self.T_su.AS.backend_name() == 'IncompressibleBackend':
            AS_limit = CP.AbstractState("INCOMP", self.T_su.fluid.split('::')[-1])
        else:
            AS_limit = CP.AbstractState("HEOS", self.T_su.fluid)
        try:
            AS_limit.update(CP.PT_INPUTS, p_t_in, T_b_in)
            Q_dot_max_tube = m_dot_t_in*abs(AS_limit.hmass() - h_t_in)
        except ValueError:
            Q_dot_max_tube = np.inf     # bank inlet temperature = saturation temperature of the tube fluid

        # Heat flux estimate of the cell [W/m2]: maximum heat rate of the cell (bank-side capacity
        # rate, full temperature difference) over the inner tube area. Read by the correlations that
        # need q (and by the automatic choice); the evaporation HTC solves q below.
        q_estimate = m_dot_b_in*AS_b.cpmass()*abs(T_b_in - T_t_in)/A_in_cell_q

        phase_b = self._phase(AS_b)
        phase_t = self._phase(AS_t)
        cond_b = self._cond_dict('fin', AS_b, h_b_in, p_b_in, T_wall, phase_b, m_dot_b_in_all, G_b,
                                 q_estimate)
        cond_t = self._cond_dict('tube', AS_t, h_t_in, p_t_in, T_wall, phase_t, self.T_su.m_dot, G_1t,
                                 q_estimate)

        # Fin side: reduced HTC referred to the total outer area, whole bank flow rate
        name = self._correlation('fin', 'htc', AS_b, self.geom_fin, cond_b)
        alpha_b = heat_transfer_coefficient(AS_b, self.geom_fin, cond_b, name)
        AS_b.update(CP.HmassP_INPUTS, h_b_in, p_b_in)

        # Tube side
        name = self._correlation('tube', 'htc', AS_t, self.geom_tube, cond_t)
        if cond_t['flow_state'] != 'EVAP':
            alpha_t = heat_transfer_coefficient(AS_t, self.geom_tube, cond_t, name)
        else:
            # Evaporation: the heat flux q of the cell is solved with the boiling HTC
            def equation(q):
                q = float(np.atleast_1d(q)[0])
                cond_q = dict(cond_t)
                cond_q['q'] = q
                AS_t.update(CP.HmassP_INPUTS, h_t_in, p_t_in)
                alpha_t_local = heat_transfer_coefficient(AS_t, self.geom_tube, cond_q, name)
                # same UA and capacity rates as section 2 below (before 2026-12-09: flow section
                # A_in_one_tube instead of the inner area, whole bank flow rate in C_b)
                R_film_t = 1 / (alpha_t_local * A_in_1_tube)
                R_film_b = 1 / (alpha_b * A_out_1_tube)
                AU = 1 / (R_film_t + R_extra + R_film_b)
                # evaporating tube fluid: infinite capacity rate (C_r = 0), as in section 2
                C_b = m_dot_b_in * AS_b.cpmass()
                NTU = max(0, AU / C_b)
                eps = 1 - np.exp(-NTU)
                Q_dot_max = C_b * abs(T_b_in - T_t_in)
                Q_dot_1_tube = min(Q_dot_max * eps, Q_dot_max_tube)
                return q - Q_dot_1_tube / A_in_cell_q

            # start from the heat flux estimate of the cell: q = 0 is also a root (boiling HTC
            # ~ q^n -> 0, Q -> 0) and the former start q = 1 W/m2 converged to it
            q_solution = fsolve(equation, q_estimate)[0]
            cond_t['q'] = q_solution
            AS_t.update(CP.HmassP_INPUTS, h_t_in, p_t_in)
            alpha_t = heat_transfer_coefficient(AS_t, self.geom_tube, cond_t, name)
        AS_t.update(CP.HmassP_INPUTS, h_t_in, p_t_in)

        # tube film + wall + fouling (both sides) + fin-side film, in series
        AU = 1/(1/(alpha_t*A_in_1_tube) + R_extra + 1/(alpha_b*A_out_1_tube))

        if self.debug == 1:
            print("alpha_b",alpha_b)
            print("alpha_t",alpha_t)
            print("-----")

        "2) Q_dot_cell : e-NTU method"

        # Capacity rates [W/K]. A two-phase side changes phase at (almost) constant temperature:
        # its capacity rate is infinite. Before 2026-12-09 a fixed C_t = 20000 W/K was used for a
        # two-phase tube fluid (and cpmass for a two-phase bank fluid).
        if phase_b == 'two-phase':
            C_b = np.inf
        else:
            C_b = m_dot_b_in * AS_b.cpmass()

        if phase_t == 'two-phase':
            C_t = np.inf
        else:
            C_t = m_dot_t_in * AS_t.cpmass()

        C_min = min(C_b, C_t)
        C_max = max(C_b, C_t)

        if np.isinf(C_min):
            # both sides two-phase: no finite capacity rate, Q = AU (T_b - T_t)
            C_r = 0.0
            NTU = np.inf
            eps = 1.0
            Q_dot_max = AU*(abs(T_b_in - T_t_in))
        elif np.isinf(C_max):
            # one side two-phase: C_r = 0, eps = 1 - exp(-NTU) for any flow arrangement
            C_r = 0.0
            NTU = max(0,AU/C_min)
            eps = 1 - np.exp(-NTU)
            Q_dot_max = C_min*(abs(T_b_in - T_t_in))
        else:
            C_r = C_min/C_max
            NTU = max(0,AU/C_min)
            # CrossFlow, both unmixed
            eps = 1 - np.exp((1/C_r)*NTU**0.22*(np.exp(-C_r*NTU**0.78)-1))
            Q_dot_max = C_min*(abs(T_b_in - T_t_in))

        Q_dot_1_tube = Q_dot_max*eps

        # two-phase tube fluid: not beyond the bank inlet temperature (see Q_dot_max_tube)
        if phase_t == 'two-phase':
            Q_dot_1_tube = min(Q_dot_1_tube, Q_dot_max_tube)

        Q_dot_1_row = Q_dot_1_tube*(self.params['n_t']/self.params['n_rows'])

        if self.debug == 1:
            print("AU", AU)
            print("C_r", C_r)
            print("NTU", NTU)
            print("eps", eps)
            print("Q_dot_max", Q_dot_max)
            print("Q_dot_1_tube", Q_dot_1_tube)
            print("Q_dot_1_row", Q_dot_1_row)

        "3) Outlet Conditions"

        if T_b_in < T_t_in:
            h_b_out = (h_b_in*m_dot_b_in + Q_dot_1_tube)/m_dot_b_in
            h_t_out = (h_t_in*m_dot_t_in - Q_dot_1_tube)/m_dot_t_in
        else:
            h_t_out = (h_t_in*m_dot_t_in + Q_dot_1_tube)/m_dot_t_in
            h_b_out = (h_b_in*m_dot_b_in - Q_dot_1_tube)/m_dot_b_in

        "4) Pressure drops of the cell (cell_pressure_drop: friction + momentum + gravity)"

        void_fraction_model = self.params.get('void_fraction_model', 'Homogeneous')
        terms_b = {'friction': 0.0, 'momentum': 0.0, 'gravity': 0.0}
        terms_t = {'friction': 0.0, 'momentum': 0.0, 'gravity': 0.0}

        # Fin side: the bank fluid crosses one row in this cell
        if self.bank_DP_on:
            n_rows_crossed = self.params['n_rows']*self.params.get('n_passes', 1)
            frac_b = 1/n_rows_crossed
            dz_b = self.params.get('dz_bank', 0.0)*frac_b
            AS_b.update(CP.HmassP_INPUTS, h_b_in, p_b_in)
            name = self._correlation('fin', 'dp', AS_b, self.geom_fin, cond_b)
            AS_b.update(CP.HmassP_INPUTS, h_b_in, p_b_in)
            terms_b = cell_pressure_drop(AS_b, self.geom_fin, cond_b, name, frac_b,
                                         h_b_in, h_b_out, dz_b, void_fraction_model)

        # Tube side: one cell = 1 / n_disc of the tube length
        if self.tube_DP_on:
            frac_t = 1/self.params['n_disc']
            dz_t = self.params.get('dz_tube', 0.0)*frac_t
            AS_t.update(CP.HmassP_INPUTS, h_t_in, p_t_in)
            name = self._correlation('tube', 'dp', AS_t, self.geom_tube, cond_t)
            AS_t.update(CP.HmassP_INPUTS, h_t_in, p_t_in)
            terms_t = cell_pressure_drop(AS_t, self.geom_tube, cond_t, name, frac_t,
                                         h_t_in, h_t_out, dz_t, void_fraction_model)

        DP_b = terms_b['friction'] + terms_b['momentum'] + terms_b['gravity']
        DP_t = terms_t['friction'] + terms_t['momentum'] + terms_t['gravity']

        # Terms kept for DP_detail
        if i_row is not None:
            for term in ('friction', 'momentum', 'gravity'):
                self.DP_cells['fin'][term][i_row, j] = terms_b[term]
                self.DP_cells['tube'][term][i_row, j] = terms_t[term]

        p_b_out = p_b_in-DP_b
        p_t_out = p_t_in-DP_t

        AS_b.update(CP.HmassP_INPUTS, h_b_out, p_b_out)
        AS_t.update(CP.HmassP_INPUTS, h_t_out, p_t_out)

        T_b_out = AS_b.T()
        T_t_out = AS_t.T()

        if self.debug == 1:
            print("-----------------")
            print("h_b_out", h_b_out)
            print("h_t_out", h_t_out)
            print("p_b_out", p_b_out)
            print("p_t_out", p_t_out)
            print("T_b_out", T_b_out)
            print("T_t_out", T_t_out)
            print("---------")

        return h_b_out, h_t_out, p_b_out, p_t_out, T_b_out, T_t_out, Q_dot_1_row

    def compute_mass(self, H_vec, P_vec, fluid, i):
        D_vec = np.zeros(len(H_vec))
        M_vec = np.zeros(len(H_vec))
        x_vec = np.zeros(len(H_vec))

        # Volume of one node [m3]: the total volume of a side is shared equally between its nodes
        # (bank: n_rows + 1 rows of n_disc nodes; tubes: n_rows rows of n_disc + 1 nodes, inlet and
        # outlet included).
        # Before 2026-12-09 the tube radius was (D_t_o - t_t)/2 instead of D_t_i/2 and the tube volume
        # was divided by n_disc for n_disc + 1 nodes (tube mass x (n_disc + 1)/n_disc).
        if np.mod(i, 2) == 0:
            Volume = self.params['B_V_tot'] / (self.params['n_disc'] * (self.params['n_rows'] + 1))
        else:
            Volume = self.params['T_V_tot'] / (self.params['n_rows'] * (self.params['n_disc'] + 1))

        # Initialize AbstractState. Incompressible fluid ('INCOMP::Name'): INCOMP backend with the
        # short name 'Name' (always single phase: Q() = -inf).
        if fluid.startswith('INCOMP::'):
            AS = CP.AbstractState("INCOMP", fluid.split('::')[-1])
        else:
            AS = CP.AbstractState("HEOS", fluid)

        for j in range(len(H_vec)):
            try:
                AS.update(CP.HmassP_INPUTS, H_vec[j], P_vec[j])
                x = AS.Q()
            except ValueError:
                x = -1  # Single-phase fallback if not two-phase

            x_vec[j] = x

            if x < 0 or x > 1:
                rho = AS.rhomass()
                D_vec[j] = rho
                M_vec[j] = rho * Volume
            else:
                AS.update(CP.PQ_INPUTS, P_vec[j], 1)
                rho_g = AS.rhomass()
                AS.update(CP.PQ_INPUTS, P_vec[j], 0)
                rho_l = AS.rhomass()

                rho_h = compute_two_phase_density(x, rho_l, rho_g)
                D_vec[j] = rho_h
                M_vec[j] = rho_h * Volume

        return [D_vec, M_vec, x_vec]

    def _bank_port_DP(self, h_out, p_out):
        """Inlet + outlet nozzle terms of the fin side for the whole bank [Pa]
        (port_pressure_drop -> TFHE_air_nozzle_DP; geom A_duct, otherwise 0 with a warning).
        Inlet state = bank supply, outlet state = mean bank outlet (h_out, p_out)."""
        # Same backend as the bank inlet connector ('INCOMP::Name': INCOMP backend, short name)
        if self.B_su.AS.backend_name() == 'IncompressibleBackend':
            AS = CP.AbstractState("INCOMP", self.B_su.fluid.split('::')[-1])
        else:
            AS = CP.AbstractState("HEOS", self.B_su.fluid)
        AS.update(CP.HmassP_INPUTS, self.B_su.h, self.B_su.p)
        cond = {'m_dot': self.B_su.m_dot, 'G': self.B_su.m_dot/self.geom_fin['A_min'],
                'p': self.B_su.p, 'D': AS.rhomass(), 'T': AS.T()}
        try:
            cond['mu'] = AS.viscosity()
            cond['cp'] = AS.cpmass()
        except ValueError:
            cond['mu'] = None
            cond['cp'] = None
        AS.update(CP.HmassP_INPUTS, h_out, p_out)
        cond['p_out'] = p_out
        cond['D_out'] = AS.rhomass()
        cond['T_out'] = AS.T()
        try:
            cond['cp_out'] = AS.cpmass()
        except ValueError:
            pass
        return port_pressure_drop(self.geom_fin, cond)


#%%

    def solve(self):
        """Solve the exchanger (see _solve_core).

        Warning summary (2026-12-14, same as hex_MB): the warnings raised during the resolution
        (correlations evaluated at every cell, e.g. Pis'mennyi validity ranges) are recorded and
        shown at the END of the solve, ONE per type: same category and same line of code. The
        first message of each type is shown, with the number of messages of this type. The
        warning still points to the line that raised it (correlation file).
        A type is shown only once per exchanger: when the same exchanger is solved again (e.g.
        in a cycle iteration), the types already shown are not repeated.
        The warning filters are not changed: only the display function (warnings.showwarning)
        is replaced during the solve, so 'ignore' / 'error' filters of the user still apply.
        """
        recorded = []                       # (category, file, line, message) of each warning
        previous_showwarning = warnings.showwarning

        def record(message, category, filename, lineno, file=None, line=None):
            recorded.append((category, filename, lineno, str(message)))

        warnings.showwarning = record
        try:
            result = self._solve_core()
        finally:
            # summary shown also when the solve fails
            warnings.showwarning = previous_showwarning
            self._show_warning_summary(recorded)
        return result

    def _show_warning_summary(self, recorded):
        """Show one warning per type (category, file, line), in the order of first occurrence,
        except the types already shown at an earlier solve of this exchanger.

        recorded : list of (category, file, line, message) recorded during the solve
        """
        first_message = {}      # (category, file, line) -> first message of this type
        count = {}              # (category, file, line) -> number of messages of this type
        for category, filename, lineno, message in recorded:
            key = (category, filename, lineno)
            if key not in first_message:
                first_message[key] = message
                count[key] = 0
            count[key] = count[key] + 1
        for key, message in first_message.items():
            if key in self._warning_types_shown:
                continue            # already shown at an earlier solve of this exchanger
            self._warning_types_shown.add(key)
            if count[key] > 1:
                message = message + f" [{count[key]} warnings of this type during the FV TFHE " \
                                    "solve, first one shown]"
            category, filename, lineno = key
            warnings.warn_explicit(message, category, filename, lineno)

    def _solve_core(self):
        self.check_calculable()
        self.check_parametrized()
        self.compute_detailed_geom()

        if self.calculable and self.parametrized:

            "------- 1) Create Finite Difference matrices ------------------------"

            self.T_matrix = np.zeros([2*self.params['n_rows'] + 1, self.params['n_disc'] + 1]) # self.create_matrix(self.n_disc, self.geom.n_rows)
            self.P_matrix = np.zeros([2*self.params['n_rows'] + 1, self.params['n_disc'] + 1]) # self.create_matrix(self.n_disc, self.geom.n_rows)
            self.H_matrix = np.zeros([2*self.params['n_rows'] + 1, self.params['n_disc'] + 1]) # self.create_matrix(self.n_disc, self.geom.n_rows)
            self.D_matrix = np.zeros([2*self.params['n_rows'] + 1, self.params['n_disc'] + 1]) # self.create_matrix(self.n_disc, self.geom.n_rows)
            self.M_matrix = np.zeros([2*self.params['n_rows'] + 1, self.params['n_disc'] + 1]) # self.create_matrix(self.n_disc, self.geom.n_rows)
            self.x_matrix = np.zeros([2*self.params['n_rows'] + 1, self.params['n_disc'] + 1]) # self.create_matrix(self.n_disc, self.geom.n_rows)
            self.Q_dot_matrix = np.zeros([2*self.params['n_rows'] + 1, self.params['n_disc'] + 1]) # self.create_matrix(self.n_disc, self.geom.n_rows)

            self.M_tube = 0
            self.M_bank = 0

            # Correlations: automatic choices of this solve and names used
            self._chosen = {}
            self.correlations = {}

            # Pressure drop terms of every cell [row, column]
            shape = (self.params['n_rows'], self.params['n_disc'] + 1)
            self.DP_cells = {}
            for side in ('fin', 'tube'):
                self.DP_cells[side] = {}
                for term in ('friction', 'momentum', 'gravity'):
                    self.DP_cells[side][term] = np.zeros(shape)

            "------- 2) Determine Which Side is Fin Side ------------------------"

            if self.params['fin_side'] == 'C':
                self.B_su = self.su_C
                self.T_su = self.su_H
                self.bank_DP_on = bool(self.params['C_DP_ON'])
                self.tube_DP_on = bool(self.params['H_DP_ON'])
            elif self.params['fin_side'] == 'H':
                self.B_su = self.su_H
                self.T_su = self.su_C
                self.bank_DP_on = bool(self.params['H_DP_ON'])
                self.tube_DP_on = bool(self.params['C_DP_ON'])
            else:
                print("Fin_Side shall either be 'C' or 'H'")

            "------- 2) Initialize the input values ------------------------"

            # Bundle Fluid
            self.T_matrix[0].fill(self.B_su.T)
            self.P_matrix[0].fill(self.B_su.p)
            self.H_matrix[0].fill(self.B_su.h)

            # Tube Fluid
            for i in range(len(self.T_matrix[:,0])):
                if np.mod(i+1,2) == 0:
                    self.T_matrix[i,0] = self.T_su.T
                    self.P_matrix[i,0] = self.T_su.p
                    self.H_matrix[i,0] = self.T_su.h

            "------- 3) Compute Heat transfer over rows ------------------------"

            i = 0
            j = 0

            # Grid: n_disc cells per tube (columns j = 0 ... n_disc - 1). Column n_disc holds only the tube
            # OUTLET states (tube rows); it is not a cell (no bank fluid there).
            n_disc = self.params['n_disc']
            for i in range(len(self.T_matrix[:,0])-1):
                if np.mod(i,2) == 0:
                    for j in range(n_disc):
                        self.H_matrix[i+2,j], self.H_matrix[i+1,j+1], self.P_matrix[i+2,j], self.P_matrix[i+1,j+1], self.T_matrix[i+2,j], self.T_matrix[i+1,j+1], self.Q_dot_matrix[i][j] = self.compute_cell(self.T_matrix[i,j], self.P_matrix[i,j], self.H_matrix[i,j], self.B_su.m_dot, self.T_matrix[i+1,j], self.P_matrix[i+1,j], self.H_matrix[i+1,j], self.T_su.m_dot/self.params['n_t'],j, i//2)

            # Bank rows: no state in column n_disc (outside the bank)
            for i in range(0, len(self.T_matrix[:,0]), 2):
                self.T_matrix[i, n_disc] = np.nan
                self.P_matrix[i, n_disc] = np.nan
                self.H_matrix[i, n_disc] = np.nan

            "------- 4) Compute Mass ------------------------"

            for i in range(len(self.T_matrix[:,0])):
                if np.mod(i,2) == 0: # Bank Fluid (columns 0 ... n_disc - 1)
                    self.D_matrix[i,:n_disc], self.M_matrix[i,:n_disc], self.x_matrix[i,:n_disc] = self.compute_mass(self.H_matrix[i,:n_disc], self.P_matrix[i,:n_disc], self.B_su.fluid,i)
                    self.D_matrix[i,n_disc] = np.nan
                    self.M_matrix[i,n_disc] = 0.0
                    self.x_matrix[i,n_disc] = np.nan
                    self.M_bank = self.M_bank + sum(self.M_matrix[i,:])
                else: # Internal Fluid
                    self.D_matrix[i,:], self.M_matrix[i,:], self.x_matrix[i,:] = self.compute_mass(self.H_matrix[i,:], self.P_matrix[i,:], self.T_su.fluid,i)
                    self.M_tube = self.M_tube + sum(self.M_matrix[i,:])

            "------- 5) Compute Outputs ------------------------"

            "4.1) Heat Rate and Mass"

            self.Q_dot = self.Q_dot_matrix.sum()

            "4.2) Outlet Conditions - Bundle Side"

            # mean over the n_disc columns of the bank (each column carries the same bank flow rate)
            h_out_mean_bundle = self.H_matrix[-1,:n_disc].mean()
            p_out_mean_bundle = self.P_matrix[-1,:n_disc].mean()

            # Inlet / outlet nozzles of the fin side (gas duct <-> bank face), once for the bank
            if self.bank_DP_on:
                DP_ports_bank = self._bank_port_DP(h_out_mean_bundle, p_out_mean_bundle)
            else:
                DP_ports_bank = 0.0
            p_out_mean_bundle = p_out_mean_bundle - DP_ports_bank

            # Pressure drop terms [Pa]: fin side = mean over the columns of the sums over the rows,
            # tube side = mean over the tubes (rows) of the sums along one tube (columns 0 to n_disc - 1)
            self.DP_detail = {'fin': {}, 'tube': {}}
            for term in ('friction', 'momentum', 'gravity'):
                fin_sums = self.DP_cells['fin'][term][:, :n_disc].sum(axis=0)
                tube_sums = self.DP_cells['tube'][term][:, :n_disc].sum(axis=1)
                self.DP_detail['fin'][term] = float(fin_sums.mean())
                self.DP_detail['tube'][term] = float(tube_sums.mean())
            self.DP_detail['fin']['ports'] = float(DP_ports_bank)
            self.DP_detail['tube']['ports'] = 0.0

            if self.params['fin_side'] == 'C':
                self.B_ex = self.ex_C
                self.T_ex = self.ex_H
            elif self.params['fin_side'] == 'H':
                self.B_ex = self.ex_H
                self.T_ex = self.ex_C
            else:
                print("Fin_Side shall either be 'C' or 'H'")

            self.B_ex.set_fluid(self.B_su.fluid)
            self.B_ex.set_m_dot(self.B_su.m_dot)

            self.B_ex.set_h(h_out_mean_bundle)
            self.B_ex.set_p(p_out_mean_bundle)


            "4.3) Outlet Conditions - Tube Side"

            p_out_tube = self.P_matrix[1,-1]
            #This assumes the pressure at the outlet of the first tube row represents the overall tube-side outlet pressure

            h_out_mean_tube = 0

            for i in range(len(self.H_matrix[:,0])-1):
                if np.mod(i,2) == 1:
                    h_out_mean_tube = h_out_mean_tube + self.H_matrix[i,-1]

            h_out_mean_tube = h_out_mean_tube / self.params['n_rows']
            #By assuming an homogeneous repartition of the total flow rate over the tubes


            self.T_ex.set_fluid(self.T_su.fluid)
            self.T_ex.set_m_dot(self.T_su.m_dot)

            self.T_ex.set_h(h_out_mean_tube)
            self.T_ex.set_p(p_out_tube)
            T_out_mean_tube=self.T_ex.T

            self.solved = True


        return
