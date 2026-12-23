"""
Off-design profile loss of a compressor-type cascade (de-swirl stator) versus incidence (2026-12-23).

Loss coefficients on the inlet dynamic head. Minimum loss omega_min at zero incidence (i = 0: inlet flow angle
of the design, metal angle), continuous there.

- Positive incidence: Aungier 2003 (Axial-Flow Compressors), as given by R. Guido, MSc thesis, Politecnico di
  Torino, 2018 (webthesis.biblio.polito.it/9199), eq. 5.12, 5.14, 5.16 and sec. 5.8; same laws in Peyvan &
  Benisi 2016 (J. Appl. Fluid Mech. 9(5)), eq. 15, 18, 19, 21. Stall incidence: loss = 2 omega_min.
  Data: NACA 65 cascades (Herrig 1957). K_sh = 1 (NACA 65, C4; 0.7 for DCA). With K_sh = 1 the Mach number does
  not move the minimum loss incidence (eq. 5.19). Not included: supercritical term (eq. 5.21).
- Negative incidence: Ferrer-Vidal et al. 2019 (J. Turbomach. 141, 121001, CC-BY), Figs. 8-11 (left), digitized:
  loss added to the minimum loss, 2D CFD of one compressor profile, incidence -80 to 0 deg, stagger 15-55 deg,
  solidity 0.5-2.5. Reading error: about 0.5 % of the full scale of each figure, up to 0.06 near i = -15 deg at
  stagger 55 deg and solidity < 1 (curves merged). The rise of the figures between -5 and 0 deg (up to 0.02 at 15 deg,
  0.12 at 55 deg) is left out. Outside the figures: value at the nearest edge. Mach correction (eq. 4-6) not included.
"""
import numpy as np
from scipy.interpolate import PchipInterpolator

FV_INCIDENCE = np.arange(-80.0, 1.0, 5.0)                 # [deg]
FV_STAGGER   = np.array([15.0, 30.0, 45.0, 55.0])         # [deg]
FV_SOLIDITY  = np.array([0.5, 0.7, 1.0, 1.5, 2.0, 2.5])   # c/s
FV_DELTA_OMEGA = np.array([
    [   # stagger 15 deg
     [0.709, 0.628, 0.545, 0.463, 0.383, 0.309, 0.241, 0.182, 0.131, 0.087, 0.050, 0.024, 0.013, 0.010, 0.006, 0.006, 0.000],
     [0.893, 0.809, 0.716, 0.620, 0.526, 0.435, 0.351, 0.274, 0.207, 0.148, 0.102, 0.066, 0.035, 0.010, 0.006, 0.006, 0.000],
     [1.028, 0.943, 0.846, 0.746, 0.644, 0.543, 0.446, 0.355, 0.270, 0.195, 0.131, 0.083, 0.047, 0.021, 0.006, 0.003, 0.000],
     [1.164, 1.086, 0.995, 0.895, 0.789, 0.682, 0.575, 0.470, 0.369, 0.275, 0.192, 0.125, 0.075, 0.035, 0.009, 0.005, 0.000],
     [1.255, 1.183, 1.096, 0.998, 0.894, 0.785, 0.672, 0.559, 0.448, 0.341, 0.245, 0.163, 0.097, 0.045, 0.015, 0.005, 0.000],
     [1.308, 1.241, 1.158, 1.063, 0.962, 0.853, 0.738, 0.620, 0.501, 0.385, 0.277, 0.185, 0.109, 0.054, 0.021, 0.008, 0.000],
    ],
    [   # stagger 30 deg
     [0.853, 0.760, 0.664, 0.568, 0.473, 0.381, 0.294, 0.217, 0.154, 0.101, 0.061, 0.026, 0.009, 0.009, 0.007, 0.004, 0.000],
     [1.127, 1.040, 0.927, 0.808, 0.687, 0.568, 0.454, 0.350, 0.259, 0.181, 0.118, 0.071, 0.032, 0.011, 0.007, 0.004, 0.000],
     [1.363, 1.256, 1.137, 1.014, 0.883, 0.747, 0.613, 0.487, 0.372, 0.270, 0.182, 0.111, 0.059, 0.022, 0.009, 0.005, 0.000],
     [1.582, 1.493, 1.385, 1.258, 1.114, 0.964, 0.816, 0.673, 0.537, 0.411, 0.298, 0.201, 0.122, 0.059, 0.016, 0.008, 0.000],
     [1.827, 1.742, 1.628, 1.491, 1.337, 1.180, 1.023, 0.867, 0.714, 0.568, 0.429, 0.300, 0.186, 0.092, 0.029, 0.009, 0.000],
     [2.042, 1.955, 1.832, 1.688, 1.533, 1.374, 1.209, 1.040, 0.870, 0.701, 0.536, 0.383, 0.245, 0.122, 0.041, 0.011, 0.000],
    ],
    [   # stagger 45 deg
     [1.143, 1.031, 0.908, 0.782, 0.657, 0.537, 0.422, 0.317, 0.229, 0.154, 0.098, 0.049, 0.027, 0.021, 0.014, 0.007, 0.000],
     [1.699, 1.549, 1.378, 1.214, 1.038, 0.862, 0.692, 0.532, 0.390, 0.271, 0.173, 0.102, 0.044, 0.021, 0.014, 0.007, 0.000],
     [2.024, 1.894, 1.738, 1.562, 1.371, 1.171, 0.971, 0.774, 0.590, 0.426, 0.287, 0.179, 0.102, 0.042, 0.017, 0.009, 0.000],
     [2.297, 2.183, 2.040, 1.867, 1.674, 1.470, 1.259, 1.045, 0.841, 0.658, 0.495, 0.354, 0.232, 0.126, 0.039, 0.019, 0.000],
     [3.024, 2.913, 2.750, 2.551, 2.330, 2.084, 1.821, 1.562, 1.311, 1.068, 0.841, 0.629, 0.433, 0.254, 0.099, 0.017, 0.000],
     [3.883, 3.751, 3.568, 3.331, 3.050, 2.745, 2.429, 2.110, 1.792, 1.483, 1.182, 0.893, 0.622, 0.387, 0.169, 0.031, 0.000],
    ],
    [   # stagger 55 deg
     [1.471, 1.311, 1.146, 0.983, 0.831, 0.675, 0.535, 0.398, 0.286, 0.194, 0.113, 0.084, 0.055, 0.041, 0.027, 0.014, 0.000],
     [2.467, 2.252, 2.038, 1.755, 1.494, 1.241, 0.990, 0.759, 0.553, 0.374, 0.237, 0.103, 0.055, 0.041, 0.027, 0.014, 0.000],
     [2.972, 2.780, 2.550, 2.291, 2.014, 1.721, 1.423, 1.134, 0.860, 0.608, 0.392, 0.236, 0.119, 0.045, 0.030, 0.015, 0.000],
     [3.199, 3.074, 2.885, 2.659, 2.412, 2.140, 1.854, 1.572, 1.294, 1.030, 0.787, 0.570, 0.378, 0.217, 0.070, 0.035, 0.000],
     [5.434, 5.209, 4.919, 4.580, 4.196, 3.769, 3.310, 2.835, 2.356, 1.885, 1.448, 1.059, 0.716, 0.414, 0.161, 0.039, 0.000],
     [8.188, 7.910, 7.563, 7.133, 6.591, 5.929, 5.185, 4.424, 3.696, 3.000, 2.342, 1.746, 1.236, 0.801, 0.405, 0.116, 0.000],
    ],
])   # [stagger, solidity, incidence]


def _weights(x, grid):
    x = min(max(x, grid[0]), grid[-1])
    k = min(int(np.searchsorted(grid, x, side="right")) - 1, len(grid) - 2)
    return k, (x - grid[k])/(grid[k + 1] - grid[k])


def negative_incidence_loss(i_deg, stagger_deg, solidity):
    """Loss added to the minimum loss at i_deg <= 0 (Ferrer-Vidal 2019). Linear in stagger and solidity."""
    if i_deg >= 0:
        return 0.0
    g, a = _weights(abs(stagger_deg), FV_STAGGER)
    s, b = _weights(solidity, FV_SOLIDITY)
    T = FV_DELTA_OMEGA
    curve = (1 - a)*((1 - b)*T[g, s] + b*T[g, s + 1]) + a*((1 - b)*T[g + 1, s] + b*T[g + 1, s + 1])
    return float(PchipInterpolator(FV_INCIDENCE, curve)(max(i_deg, FV_INCIDENCE[0])))


def positive_stall_incidence(beta1_deg, camber_deg, M1=0.0, K_sh=1.0):
    """
    Incidence [deg] from minimum loss to positive stall (Aungier). beta1_deg: inlet flow angle at minimum loss.
    Eq. 5.12, R_s = 10.3 + (2.92 - beta_1s/15.6) camber/8.2 with beta_1s = beta1 + R_s, solved for R_s.
    """
    R_s = (10.3 + (2.92 - beta1_deg/15.6)*camber_deg/8.2)/(1 + camber_deg/(15.6*8.2))
    if R_s <= 0:
        raise ValueError(f"no positive stall incidence for beta1 = {beta1_deg:.1f} deg, camber = {camber_deg:.1f} deg: "
                         "outside the NACA 65 data")
    return R_s/(1 + 0.5*K_sh*M1**3)


def off_design_profile_loss(omega_min, i_deg, beta1_deg, camber_deg, stagger_deg, solidity, M1=0.0):
    """Profile loss coefficient at incidence i_deg (positive: more turning), from the minimum loss omega_min."""
    if i_deg <= 0:
        return omega_min + negative_incidence_loss(i_deg, stagger_deg, solidity)
    xi = i_deg/positive_stall_incidence(beta1_deg, camber_deg, M1)
    return omega_min*(1 + xi**2 if xi <= 1 else 2*xi)      # 2 + 2 (xi - 1) beyond stall
