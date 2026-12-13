import numpy as np
import pytest

from dlsfibril import (cumulants_fit, default_tau, fit_rod, parse_correlogram,
                       simulate_g2, sphere_diffusion)


def test_cumulants_monodisperse_sphere():
    from dlsfibril import q_vector
    tau = default_tau()
    q = q_vector(173, 633e-9, 1.33)
    gamma = sphere_diffusion(200e-9) * q**2
    g2 = 1 + 0.9 * np.exp(-2 * gamma * tau)
    res = cumulants_fit(tau, g2)
    assert res.z_average_m == pytest.approx(200e-9, rel=1e-3)
    assert abs(res.pdi) < 1e-3
    assert res.beta == pytest.approx(0.9, rel=1e-3)


@pytest.mark.parametrize("L_true", [0.3e-6, 3e-6])
def test_fit_rod_recovers_length(L_true):
    tau = default_tau()
    g2 = simulate_g2(tau, L_true, 10e-9, 0.3, 0.9, 2e-3, seed=0)
    res = fit_rod(tau, g2, 10e-9)
    assert res.success
    assert res.L_median_m == pytest.approx(L_true, rel=0.05)
    assert res.sigma_ln == pytest.approx(0.3, abs=0.1)
    assert res.beta == pytest.approx(0.9, abs=0.02)
    assert res.rms_residual < 0.004


def test_fit_rod_warns_for_long_rods():
    tau = default_tau()
    g2 = simulate_g2(tau, 3e-6, 10e-9, 0.3, 0.9, 2e-3, seed=0)
    res = fit_rod(tau, g2, 10e-9)
    assert any("qL" in w for w in res.warnings)


def test_parse_messy_text():
    tau = default_tau(50)
    g2 = 1 + 0.8 * np.exp(-tau / 1e-4)
    text = "Correlogram export\nLag time (us)\tg2-1\n\n" + "\n".join(
        f"{t * 1e6:.6g}\t{g - 1:.6f}" for t, g in zip(tau, g2))
    t2, y2 = parse_correlogram(text, "us", g2_minus_one=True)
    assert len(t2) == 50
    assert np.allclose(t2, tau, rtol=1e-5)
    assert np.allclose(y2, g2, atol=1e-6)


def test_parse_rejects_too_little_data():
    with pytest.raises(ValueError):
        parse_correlogram("1,2\n3,4\n")
