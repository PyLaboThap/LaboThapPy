# -*- coding: utf-8 -*-
"""
Created on Fri Feb 28 15:17:12 2025

@author: marie
"""
import numpy as np

# Below this distance to C_r = 0 or C_r = 1 the limit formulas are used (the general formulas give
# 0/0 or 1/0 there)
C_R_TOLERANCE = 1e-9


def e_NTU(NTU, C_r, params):
    """
    Effectiveness of a heat exchanger from its NTU and heat capacity ratio.

    Arguments:
        NTU    : number of transfer units UA / C_min [-]
        C_r    : heat capacity rate ratio C_min / C_max, 0 <= C_r <= 1 [-]
        params : dictionary with
                 'Flow_Type' : 'CounterFlow', 'ParallelFlow', 'CrossFlow_Unmixed',
                               'CrossFlow_Mixed' (C_max mixed, C_min unmixed),
                               'ShellAndTube_1_2' (one shell pass, 2, 4, ... tube passes),
                               'ShellAndTube_n_passes' (n shells in series, each one shell pass
                               and 2, 4, ... tube passes)
                 'n_shell_pass' : number of shells n (only for 'ShellAndTube_n_passes') [-]

    Returns:
        eps : effectiveness Q / Q_max [-]

    Reference: Incropera, DeWitt, Bergman, Lavine, Fundamentals of Heat and Mass Transfer,
    Table 11.3 (effectiveness relations). Same relations in Shah & Sekulic, Fundamentals of Heat
    Exchanger Design (2003). TODO: equation numbers of the edition used (not checked).
        - 'CrossFlow_Unmixed' is the usual APPROXIMATE relation (both fluids unmixed).
        - 'ShellAndTube_n_passes': the total NTU is shared equally between the n shells
          (NTU of one shell = NTU / n), eps_1 = one-shell relation of 'ShellAndTube_1_2'.
        - C_r = 0 (one fluid changes phase): eps = 1 - exp(-NTU) for every flow type.
        - C_r = 1: counterflow eps = NTU / (1 + NTU); n shells eps = n eps_1 / (1 + (n - 1) eps_1).
    """
    flow_type = params['Flow_Type']

    # One fluid with an infinite capacity rate (phase change): same relation for every flow type
    if C_r < C_R_TOLERANCE:
        eps = 1 - np.exp(-NTU)
        return eps

    if flow_type == "CounterFlow":
        if abs(1 - C_r) < C_R_TOLERANCE:
            # balanced counterflow (limit of the general relation for C_r -> 1)
            eps = NTU / (1 + NTU)
        else:
            exp_term = np.exp(-NTU * (1 - C_r))
            eps = (1 - exp_term) / (1 - C_r * exp_term)

    elif flow_type == "ParallelFlow":
        eps = (1 - np.exp(-NTU * (1 + C_r))) / (1 + C_r)

    elif flow_type == "CrossFlow_Unmixed":
        # approximate relation, both fluids unmixed
        eps = 1 - np.exp((1 / C_r) * (NTU ** 0.22) * (np.exp(-C_r * (NTU ** 0.78)) - 1))

    elif flow_type == "CrossFlow_Mixed":
        # C_max mixed, C_min unmixed
        eps = (1 / C_r) * (1 - np.exp(-C_r * (1 - np.exp(-NTU))))

    elif flow_type == "ShellAndTube_1_2":
        # one shell pass, 2, 4, ... tube passes
        root = np.sqrt(1 + C_r**2)
        exp_term = np.exp(-NTU * root)
        eps = 2 / (1 + C_r + root * (1 + exp_term) / (1 - exp_term))

    elif flow_type == "ShellAndTube_n_passes":
        n = params["n_shell_pass"]

        # Effectiveness of ONE shell (one shell pass relation), with its share NTU / n of the NTU
        NTU_1 = NTU / n
        root = np.sqrt(1 + C_r**2)
        exp_term = np.exp(-NTU_1 * root)
        eps_1 = 2 / (1 + C_r + root * (1 + exp_term) / (1 - exp_term))

        # n identical shells in series (counterflow arrangement of the shells)
        if abs(1 - C_r) < C_R_TOLERANCE:
            eps = n * eps_1 / (1 + (n - 1) * eps_1)
        else:
            ratio = (1 - eps_1 * C_r) / (1 - eps_1)
            eps = (ratio**n - 1) / (ratio**n - C_r)

    else:
        raise ValueError(f"Flow_Type '{flow_type}' not recognized or not implemented")

    return eps


#Correlation from Fundamentals Of Heat And Mass Transfer Frank P Incropera
