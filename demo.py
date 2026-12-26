"""Compare the three rules on two integrals whose exact values are known."""
import math

from integrate import observed_order, romberg, simpson, trapezoid

cases = [
    ("sin(x) on [0, pi]", math.sin, 0.0, math.pi, 2.0),
    ("exp(x) on [0, 1]", math.exp, 0.0, 1.0, math.e - 1),
    ("1/(1+x^2) on [0, 1]", lambda x: 1 / (1 + x * x), 0.0, 1.0, math.pi / 4),
]

print("error at n=64")
print(f"  {'integral':<22} {'trapezoid':>12} {'simpson':>12} {'romberg':>12}")
for label, function, a, b, exact in cases:
    t = abs(trapezoid(function, a, b, 64) - exact)
    s = abs(simpson(function, a, b, 64) - exact)
    r = abs(romberg(function, a, b, 6) - exact)
    print(f"  {label:<22} {t:>12.3e} {s:>12.3e} {r:>12.3e}")

print()
print("observed convergence order on sin(x), doubling n")
for n in (8, 16, 32, 64):
    t_coarse = abs(trapezoid(math.sin, 0.0, math.pi, n) - 2.0)
    t_fine = abs(trapezoid(math.sin, 0.0, math.pi, 2 * n) - 2.0)
    s_coarse = abs(simpson(math.sin, 0.0, math.pi, n) - 2.0)
    s_fine = abs(simpson(math.sin, 0.0, math.pi, 2 * n) - 2.0)
    print(f"  n={n:<3} trapezoid p={observed_order(t_coarse, t_fine):.3f}   simpson p={observed_order(s_coarse, s_fine):.3f}")

print()
print("order depends on smoothness: sqrt(x) has an infinite slope at 0, and the order drops")
for label, function, exact in (("sqrt(x) on [0,1]", math.sqrt, 2 / 3),
                               ("|x-0.3| on [0,1]", lambda x: abs(x - 0.3), 0.29)):
    for n in (32, 128, 512):
        t_coarse = abs(trapezoid(function, 0.0, 1.0, n) - exact)
        t_fine = abs(trapezoid(function, 0.0, 1.0, 2 * n) - exact)
        s_coarse = abs(simpson(function, 0.0, 1.0, n) - exact)
        s_fine = abs(simpson(function, 0.0, 1.0, 2 * n) - exact)
        print(f"  {label:<18} n={n:<4} trapezoid p={observed_order(t_coarse, t_fine):.2f}"
              f"  simpson p={observed_order(s_coarse, s_fine):.2f}")
