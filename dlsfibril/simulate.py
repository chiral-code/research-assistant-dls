"""Forward model: intensity autocorrelation g2(tau) for a population of rigid rods."""

from __future__ import annotations

import numpy as np
from scipy.special import sici

from .physics import q_vector, rod_diffusion


def rod_form_factor(qL):
    """Orientationally averaged form factor of an infinitely thin rod.

    P(x) = 2 Si(x)/x - [sin(x/2) / (x/2)]^2,  x = qL,  P(0) = 1.
    """
    x = np.maximum(np.asarray(qL, dtype=float), 1e-9)
    si, _ = sici(x)
    return 2 * si / x - (np.sin(x / 2) / (x / 2)) ** 2


def length_grid(L_med_m: float, sigma_ln: float, n_bins: int = 60):
    """Lognormal length grid (+/- 3 sigma) and number weights per bin."""
    z = np.linspace(-3, 3, n_bins)
    L = L_med_m * np.exp(sigma_ln * z)
    number = np.exp(-z**2 / 2)
    return L, number / number.sum()


def intensity_weights(L, number, d_m: float, q: float):
    """Intensity weight per bin: N * M^2 * P(qL), with mass M ~ L at fixed d."""
    w = number * L**2 * rod_form_factor(q * L)
    return w / w.sum()


def g1_model(tau_s, L_med_m, d_m, sigma_ln=0.3, *, theta_deg=173.0,
             wavelength_m=633e-9, n_medium=1.33, T=298.15, eta=0.89e-3,
             n_bins=60):
    """Field autocorrelation g1(tau) for lognormally distributed rigid rods.

    Uses translational diffusion only. This is the same simplification the
    fitter uses; it is good for qL < ~3 and increasingly biased above that.
    """
    q = q_vector(theta_deg, wavelength_m, n_medium)
    L, number = length_grid(L_med_m, max(sigma_ln, 1e-6), n_bins)
    w = intensity_weights(L, number, d_m, q)
    Dt, _ = rod_diffusion(L, d_m, T, eta)
    return (w[:, None] * np.exp(-np.outer(Dt * q**2, np.asarray(tau_s)))).sum(0)


def g2_model(tau_s, L_med_m, d_m, sigma_ln=0.3, beta=0.9, baseline=1.0, **kw):
    """Noise-free g2(tau) = baseline * (1 + beta * g1^2)."""
    g1 = g1_model(tau_s, L_med_m, d_m, sigma_ln, **kw)
    return baseline * (1 + beta * g1**2)


def simulate_g2(tau_s, L_med_m, d_m, sigma_ln=0.3, beta=0.9, noise=2e-3,
                seed=None, **kw):
    """g2_model plus Gaussian noise of standard deviation `noise`."""
    rng = np.random.default_rng(seed)
    g2 = g2_model(tau_s, L_med_m, d_m, sigma_ln, beta, **kw)
    return g2 + rng.normal(0.0, noise, g2.shape)


def default_tau(n: int = 200, t_min: float = 1e-7, t_max: float = 1.0):
    """Log-spaced lag times similar to a commercial correlator."""
    return np.logspace(np.log10(t_min), np.log10(t_max), n)
