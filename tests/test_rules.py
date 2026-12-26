import math

import pytest

from integrate import observed_order, romberg, simpson, trapezoid


def square(x):
    return x * x


def sine(x):
    return math.sin(x)


def test_simpson_is_exact_for_quadratics():
    assert simpson(square, 0, 1, 2) == pytest.approx(1 / 3, abs=1e-12)
    assert simpson(square, 0, 3, 10) == pytest.approx(9.0, abs=1e-12)


def test_trapezoid_is_exact_for_lines():
    assert trapezoid(lambda x: 2 * x + 1, 0, 1, 1) == pytest.approx(2.0)
    assert trapezoid(square, 0, 1, 100) == pytest.approx(1 / 3, abs=1e-3)


def test_sine_on_a_half_period():
    assert simpson(sine, 0, math.pi, 100) == pytest.approx(2.0, abs=1e-7)
    assert trapezoid(sine, 0, math.pi, 1000) == pytest.approx(2.0, abs=1e-5)


def test_romberg_is_very_accurate():
    assert romberg(sine, 0, math.pi, levels=6) == pytest.approx(2.0, abs=1e-10)
    assert romberg(square, 0, 1, levels=5) == pytest.approx(1 / 3, abs=1e-12)


def test_observed_order_matches_theory():
    exact = 1 / 3
    coarse = abs(trapezoid(square, 0, 1, 100) - exact)
    fine = abs(trapezoid(square, 0, 1, 200) - exact)
    assert observed_order(coarse, fine) == pytest.approx(2.0, abs=0.05)


def test_odd_n_is_rounded_up_in_simpson():
    assert simpson(square, 0, 1, 3) == pytest.approx(1 / 3, abs=1e-12)


def test_validation():
    with pytest.raises(ValueError):
        trapezoid(square, 1, 1)
    with pytest.raises(ValueError):
        trapezoid(square, 0, 1, 0)
    with pytest.raises(ValueError):
        romberg(square, 0, 1, levels=0)
    with pytest.raises(ValueError):
        observed_order(0.0, 0.1)
    with pytest.raises(ValueError):
        observed_order(0.1, 0.01, refinement=1)
