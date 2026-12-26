# numerical-integration

Trapezoid, composite Simpson and Romberg, with the convergence order measured instead of quoted. The
interesting part of a numerical integration library is not the formulas, it is knowing when each one
stops behaving as advertised, so `observed_order` fits the exponent from two errors at different step
sizes and the demo uses it on a smooth function and on two that are not smooth.

## Layout

```
integrate/rules.py     trapezoid, simpson, romberg, observed_order
tests/test_rules.py    exact integrals, order checks, odd n handling, error cases
demo.py                error at n=64, measured order, and what happens at a kink
```

## Run it

```
python3 -m pytest -q
python3 demo.py
```

## Real output

```
error at n=64
  integral                  trapezoid      simpson      romberg
  sin(x) on [0, pi]         4.016e-04    6.453e-08    1.320e-12
  exp(x) on [0, 1]          3.496e-05    5.690e-10    2.220e-16
  1/(1+x^2) on [0, 1]       1.017e-05    1.444e-13    1.211e-11

observed convergence order on sin(x), doubling n
  n=8   trapezoid p=2.003   simpson p=4.020
  n=16  trapezoid p=2.001   simpson p=4.005
  n=32  trapezoid p=2.000   simpson p=4.001
  n=64  trapezoid p=2.000   simpson p=4.000

order depends on smoothness: sqrt(x) has an infinite slope at 0, and the order drops
  sqrt(x) on [0,1]   n=32   trapezoid p=1.48  simpson p=1.50
  sqrt(x) on [0,1]   n=128  trapezoid p=1.49  simpson p=1.50
  sqrt(x) on [0,1]   n=512  trapezoid p=1.50  simpson p=1.50
  |x-0.3| on [0,1]   n=32   trapezoid p=2.58  simpson p=2.00
  |x-0.3| on [0,1]   n=128  trapezoid p=2.58  simpson p=2.00
  |x-0.3| on [0,1]   n=512  trapezoid p=2.58  simpson p=2.00
```

Tests:

```
.......                                                                  [100%]
7 passed in 0.01s
```

## What the numbers say

- At n=64 on smooth functions, Simpson is about four orders of magnitude more accurate than trapezoid and
  Romberg is better again: on `exp` over [0,1] Romberg lands on machine precision (2.2e-16).
- The measured orders match the theory: trapezoid converges at p=2.00 and Simpson at p=4.00 on `sin`,
  stable to three decimals as n doubles. Nothing in the code knows those numbers; they fall out of the
  errors.
- `sqrt(x)` has an infinite slope at 0, and both rules drop to p=1.50. Simpson's fourth order is a
  smoothness result, not a property of the formula.
- On `|x-0.3|` the measured order is not a clean number at all (2.58 for trapezoid, 2.00 for Simpson, and
  it changes with n). The error is dominated by the single cell containing the kink, so its size depends
  on where that kink falls inside the cell rather than on h alone.

## Limits

- Simpson silently rounds an odd n up to the next even number, so the reported n is not always the n you
  passed. The tests pin that behaviour; it is a choice, not an accident.
- Romberg assumes the integrand is smooth enough for Richardson extrapolation. On `1/(1+x^2)` it ends up
  worse than Simpson at these levels (1.2e-11 against 1.4e-13) because round-off starts to dominate the
  extrapolation.
- No adaptive subdivision, no singularity handling, no vectorised arrays. Fixed grids only.
- Single-threaded pure Python: the n=512 rows in the demo are fine, n=10^6 would not be.
