"""Numerical integration with the error behaviour measured rather than assumed.

Trapezoid is second order, Simpson's rule is fourth order for smooth functions, and Romberg applies
Richardson extrapolation to the trapezoid rule so the error drops much faster. `observed_order` fits the
convergence exponent from two errors, which is how the demo checks the theory instead of quoting it.
"""
from __future__ import annotations

import math


def _check(a: float, b: float, n: int) -> None:
    if b <= a:
        raise ValueError("b must be greater than a")
    if n < 1:
        raise ValueError("n must be at least 1")


def trapezoid(function, a: float, b: float, n: int = 100) -> float:
    _check(a, b, n)
    h = (b - a) / n
    total = 0.5 * (function(a) + function(b))
    for index in range(1, n):
        total += function(a + index * h)
    return total * h


def simpson(function, a: float, b: float, n: int = 100) -> float:
    """Composite Simpson's rule. n must be even; an odd n is rounded up."""
    _check(a, b, n)
    if n % 2:
        n += 1
    h = (b - a) / n
    total = function(a) + function(b)
    for index in range(1, n):
        total += (4 if index % 2 else 2) * function(a + index * h)
    return total * h / 3


def romberg(function, a: float, b: float, levels: int = 6) -> float:
    """Richardson extrapolation on the trapezoid rule."""
    _check(a, b, 1)
    if levels < 1:
        raise ValueError("levels must be at least 1")
    table = [[0.0] * levels for _ in range(levels)]
    for level in range(levels):
        table[level][0] = trapezoid(function, a, b, 2 ** level)
        for order in range(1, level + 1):
            factor = 4 ** order
            table[level][order] = (factor * table[level][order - 1] - table[level - 1][order - 1]) / (factor - 1)
    return table[levels - 1][levels - 1]


def observed_order(coarse_error: float, fine_error: float, refinement: int = 2) -> float:
    """Estimate p in error ~ h**p from two errors at step sizes differing by `refinement`."""
    if coarse_error <= 0 or fine_error <= 0:
        raise ValueError("errors must be positive")
    if refinement <= 1:
        raise ValueError("refinement must be greater than 1")
    return math.log(coarse_error / fine_error) / math.log(refinement)
