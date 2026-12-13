"""Fitting: ISO 22412-style cumulants and a direct rigid-rod fit to g2(tau)."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import least_squares

from .physics import model_warnings, q_vector, sphere_diameter_from_D
from .simulate import g2_model


@dataclass
class CumulantsResult:
    z_average_m: float      # intensity-weighted sphere-equivalent diameter
    pdi: float              # polydispersity index mu2 / Gamma^2
    gamma: float            # mean decay rate, 1/s
    beta: float             # intercept
    n_points: int           # points used in the fit


@dataclass
class RodFitResult:
    L_median_m: float
    L_rel_err: float        # statistical only (from the Jacobian)
    sigma_ln: float
    beta: float
    baseline: float
    rms_residual: float
    success: bool
    warnings: list[str] = field(default_factory=list)


def cumulants_fit(tau_s, g2, *, theta_deg=173.0, wavelength_m=633e-9,
                  n_medium=1.33, T=298.15, eta=0.89e-3, g1_cutoff=0.3):
    """Second-order cumulants on ln(g2 - 1), like instrument software reports.

    Uses points where g1 > g1_cutoff, assumes a baseline of 1.
    """
    tau = np.asarray(tau_s, dtype=float)
    y = np.asarray(g2, dtype=float) - 1.0
    beta0 = np.mean(y[:3])
    mask = y > beta0 * g1_cutoff**2
    # stop at the first point that drops below the cutoff
    first_bad = np.argmin(mask) if not mask.all() else len(mask)
    idx = np.arange(first_bad)
    if len(idx) < 5:
        raise ValueError("Too few points above the cutoff for a cumulants fit.")
    t, ly = tau[idx], np.log(y[idx])
    c2, c1, c0 = np.polyfit(t, ly, 2, w=y[idx])  # weight: noise in ln grows as y shrinks
    gamma = -c1 / 2
    mu2 = c2
    q = q_vector(theta_deg, wavelength_m, n_medium)
    D = gamma / q**2
    return CumulantsResult(
        z_average_m=float(sphere_diameter_from_D(D, T, eta)),
        pdi=float(mu2 / gamma**2),
        gamma=float(gamma),
        beta=float(np.exp(c0)),
        n_points=int(len(idx)),
    )


def fit_rod(tau_s, g2, d_m, *, L0_m=None, sigma0=0.3, theta_deg=173.0,
            wavelength_m=633e-9, n_medium=1.33, T=298.15, eta=0.89e-3,
            fit_baseline=True):
    """Fit median length, lognormal width, beta (and baseline) with d fixed.

    DLS cannot separate L and d from one angle, so d must come from AFM
    height or TEM. Because d enters only through ln(L/d), a 2x error in d
    shifts L by about 15 percent for micron rods and about 30 percent for
    200 nm rods (see scripts/benchmark.py).
    """
    tau = np.asarray(tau_s, dtype=float)
    g2 = np.asarray(g2, dtype=float)
    kw = dict(theta_deg=theta_deg, wavelength_m=wavelength_m,
              n_medium=n_medium, T=T, eta=eta)

    if L0_m is None:
        from .physics import length_from_dh
        try:
            cum = cumulants_fit(tau, g2, **kw)
            L0_m = length_from_dh(cum.z_average_m, d_m, T, eta)
        except ValueError:
            L0_m = 1e-6

    def unpack(x):
        lnL, s, b = x[:3]
        base = x[3] if fit_baseline else 1.0
        return np.exp(lnL), s, b, base

    def resid(x):
        L, s, b, base = unpack(x)
        return g2_model(tau, L, d_m, s, b, base, **kw) - g2

    x0 = [np.log(L0_m), sigma0, max(min(g2[:3].mean() - 1, 1.0), 0.05)]
    lb = [np.log(3 * d_m), 0.01, 0.01]
    ub = [np.log(1e-3), 1.0, 1.2]
    if fit_baseline:
        x0.append(1.0); lb.append(0.9); ub.append(1.1)
    x0 = np.clip(x0, np.array(lb) + 1e-9, np.array(ub) - 1e-9)

    res = least_squares(resid, x0, bounds=(lb, ub), x_scale="jac")
    L, s, b, base = unpack(res.x)
    rms = float(np.sqrt(np.mean(res.fun**2)))

    # covariance of ln L -> relative error on L
    try:
        J = res.jac
        dof = max(len(tau) - len(res.x), 1)
        cov = np.linalg.inv(J.T @ J) * (res.fun @ res.fun) / dof
        L_rel = float(np.sqrt(cov[0, 0]))
    except np.linalg.LinAlgError:
        L_rel = float("nan")

    q = q_vector(theta_deg, wavelength_m, n_medium)
    warns = model_warnings(L, d_m, q)
    if s > 0.95:
        warns.append("Length distribution width hit its upper bound: the sample is "
                     "too polydisperse (or aggregated) for this model.")
    if rms > 0.01:
        warns.append("Large residuals: a single lognormal population of rigid rods "
                     "does not describe this data (bundles, aggregates, dust, "
                     "or flexibility).")
    return RodFitResult(float(L), L_rel, float(s), float(b), float(base), rms,
                        bool(res.success), warns)
