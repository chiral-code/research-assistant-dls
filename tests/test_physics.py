import numpy as np
import pytest

from dlsfibril import (length_from_dh, q_vector, rod_diffusion, rod_form_factor,
                       sphere_diameter_from_D, sphere_diffusion, water_viscosity)


def test_water_viscosity_25C():
    assert water_viscosity(298.15) == pytest.approx(0.89e-3, rel=0.01)


def test_q_backscatter_nano():
    # 173 deg, 633 nm, water: 1/q is about 38 nm
    q = q_vector(173, 633e-9, 1.33)
    assert 1 / q == pytest.approx(37.9e-9, rel=0.01)


def test_stokes_einstein_roundtrip():
    D = sphere_diffusion(100e-9)
    assert sphere_diameter_from_D(D) == pytest.approx(100e-9)


def test_rod_diffusion_decreases_with_length():
    Dt, Dr = rod_diffusion(np.array([100e-9, 1e-6, 10e-6]), 10e-9)
    assert np.all(np.diff(Dt) < 0)
    assert np.all(np.diff(Dr) < 0)


def test_rod_mode_known_example():
    # Apparent Rh = 50 nm (d_h = 100 nm) with a 10 nm fibril -> ~400 nm rod
    L = length_from_dh(100e-9, 10e-9)
    assert L == pytest.approx(402e-9, rel=0.01)


def test_rod_mode_inverts_forward_model():
    L_true, d = 2.5e-6, 8e-9
    Dt, _ = rod_diffusion(L_true, d)
    d_h = sphere_diameter_from_D(Dt)
    assert length_from_dh(d_h, d) == pytest.approx(L_true, rel=1e-6)


def test_rod_mode_weak_diameter_dependence():
    L5 = length_from_dh(900e-9, 5e-9)
    L20 = length_from_dh(900e-9, 20e-9)
    assert 1.1 < L5 / L20 < 1.4


def test_form_factor_limits():
    assert rod_form_factor(1e-8) == pytest.approx(1.0, abs=1e-9)
    # Guinier: P ~ 1 - x^2/36 for a thin rod
    assert rod_form_factor(0.3) == pytest.approx(1 - 0.09 / 36, abs=1e-5)
    # Large x: P ~ pi/x
    assert rod_form_factor(1000.0) == pytest.approx(np.pi / 1000, rel=0.01)
