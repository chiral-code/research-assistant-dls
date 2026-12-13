"""dlsfibril: estimate the length of rod-like particles from DLS data.

Standard DLS software reports a sphere-equivalent size. For fibrils and other
high-aspect-ratio particles that number is not a length. This package models
rigid rods explicitly.
"""

from .fit import CumulantsResult, RodFitResult, cumulants_fit, fit_rod
from .io import parse_correlogram
from .physics import (K_B, length_from_dh, model_warnings, q_vector,
                      rod_diffusion, sphere_diameter_from_D, sphere_diffusion,
                      water_viscosity)
from .simulate import (default_tau, g1_model, g2_model, rod_form_factor,
                       simulate_g2)

__version__ = "0.1.0"

__all__ = [
    "K_B", "q_vector", "water_viscosity", "sphere_diffusion",
    "sphere_diameter_from_D", "rod_diffusion", "length_from_dh",
    "model_warnings", "rod_form_factor", "g1_model", "g2_model",
    "simulate_g2", "default_tau", "cumulants_fit", "fit_rod",
    "CumulantsResult", "RodFitResult", "parse_correlogram", "__version__",
]
