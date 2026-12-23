"""
Blade section geometry for the turbomachinery sizing (2026-12-17, Basile: "Pritchard + NACA 65", tools in
correlations/turbomachinery, imported by the sizing codes):
- pritchard: eleven-parameter axial turbine airfoil (Pritchard, ASME 85-GT-219, 1985);
- bezier: axial turbine sections made of Bezier curves (Agromayor et al. 2021), 2026-12-23;
- naca65: NACA 65-series compressor sections (NACA Report 824) and their cascade design point (NACA RM L51G31,
  digitized charts in naca65_cascade_data);
- lieblein: reference incidence and deviation rules of Lieblein (NASA SP-36 ch. VI, digitized charts in
  lieblein_cascade_data) and the NACA 65 camber and setting for a required turning (2026-12-17 q);
- stacking: stacking of cylindrical sections into 3D coordinates and a plain-text export.
"""

from .pritchard import (pritchard_section, pritchard_section_chord, pritchard_section_tmax,
                        pritchard_section_chord_tmax, mirror, blade_pitch,
                        default_axial_chord, default_throat, edge_radius_from_blockage, cubic_two_points_two_slopes)
from .bezier import bezier_section_throat_tmax, bezier_row
from .naca65 import (naca65_section, naca65_cascade_section, naca65_design, design_turning,
                     design_angle_of_attack, mean_line_a1, thickness)
from .lieblein import (lieblein_design, reference_incidence, reference_deviation, equivalent_camber,
                       Cl0_from_equivalent_camber, diffusion_factor)
from .stacking import stack_sections, section_reference_point, write_sections_xyz
