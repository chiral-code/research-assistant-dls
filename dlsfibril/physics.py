"""Physical models: scattering vector, viscosity, sphere and rigid-rod diffusion.

All functions use SI units (m, s, K, Pa*s) unless a name says otherwise.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

K_B = 1.380649e-23  # Boltzmann constant, J/K


def q_vector(theta_deg: float, wavelength_m: float, n_medium: float) -> float:
    """Scattering vector magnitude q = 4*pi*n/lambda * sin(theta/2), in 1/m."""
    return 4 * np.pi * n_medium / wavelength_m * np.sin(np.radians(theta_deg) / 2)


def water_viscosity(T_kelvin: float) -> float:
    """Viscosity of water in Pa*s (Vogel equation, good from ~273 to 373 K)."""
    return 2.414e-5 * 10 ** (247.8 / (T_kelvin - 140.0))


def sphere_diffusion(d_h_m, T: float = 298.15, eta: float = 0.89e-3):
    """Stokes-Einstein translational diffusion of a sphere of diameter d_h."""
    return K_B * T / (3 * np.pi * eta * np.asarray(d_h_m, dtype=float))


def sphere_diameter_from_D(D, T: float = 298.15, eta: float = 0.89e-3):
    """Inverse Stokes-Einstein: hydrodynamic diameter from D."""
    return K_B * T / (3 * np.pi * eta * np.asarray(D, dtype=float))


def rod_end_corrections(p):
    """Tirado & Garcia de la Torre (1979/1980) end-effect corrections.

    Returns (nu, delta) for translational and rotational diffusion.
    Fitted for aspect ratio 2 <= p <= 30; outside that range they are
    extrapolated (fine for the log-dominated translational term, rougher
    for rotation).
    """
    p = np.asarray(p, dtype=float)
    nu = 0.312 + 0.565 / p - 0.100 / p**2
    delta = -0.662 + 0.917 / p - 0.050 / p**2
    return nu, delta


def rod_diffusion(L_m, d_m, T: float = 298.15, eta: float = 0.89e-3):
    """Translational and rotational diffusion of a rigid cylinder.

    D_t = kT (ln p + nu) / (3 pi eta L)
    D_r = 3 kT (ln p + delta) / (pi eta L^3)
    with p = L/d. Accepts scalars or arrays for L_m.

    Returns (D_t [m^2/s], D_r [1/s]).
    """
    L = np.asarray(L_m, dtype=float)
    p = L / d_m
    nu, delta = rod_end_corrections(p)
    Dt = K_B * T * (np.log(p) + nu) / (3 * np.pi * eta * L)
    Dr = 3 * K_B * T * (np.log(p) + delta) / (np.pi * eta * L**3)
    return Dt, Dr


def length_from_dh(d_h_m: float, d_m: float, T: float = 298.15,
                   eta: float = 0.89e-3) -> float:
    """Rod length whose translational D matches a sphere-equivalent d_h.

    This is the "rod mode" inversion: the instrument reports an apparent
    sphere diameter; given an independent fibril diameter (AFM height, TEM),
    solve for the rigid-rod length with the same D_t.
    """
    target = K_B * T / (3 * np.pi * eta * d_h_m)

    def f(L):
        return float(rod_diffusion(L, d_m, T, eta)[0]) - target

    lo, hi = 1.01 * d_m, 1e-2
    if f(lo) < 0:
        raise ValueError("d_h is too small for a rod of this diameter "
                         "(a stubby rod already diffuses slower).")
    return brentq(f, lo, hi, xtol=1e-15, rtol=1e-10)


def model_warnings(L_m: float, d_m: float, q: float) -> list[str]:
    """Plain-language flags for when the simple rigid-rod picture is shaky."""
    msgs = []
    p = L_m / d_m
    qL = q * L_m
    if p > 30:
        msgs.append(f"Aspect ratio p = {p:.0f} is beyond the fitted range of the "
                    "Tirado/Garcia de la Torre corrections (2 to 30). The log term "
                    "dominates, so lengths are usable but approximate.")
    if qL > 3:
        msgs.append(f"qL = {qL:.1f} > 3: rotation and internal modes contribute to "
                    "the decay at this angle, so single-angle lengths are biased. "
                    "Multi-angle data (extrapolate to q -> 0) is the fix.")
    if L_m > 1e-6:
        msgs.append("Fibrils longer than ~1 µm are often semi-flexible; a "
                    "worm-like-chain model may describe them better than a rigid rod.")
    return msgs
