#!/usr/bin/env python3
"""Exact repair for the uncovered upper no-reentry seam.

Place this file in artifact/round3/ and run it after
n9_nonpal_core_unique_sigma.py. It closes A in [0.6476,r52), where that
script proves r52 lies in (0.6476,0.6477).

The unique-root theorem gives one sigma-root in (0,1), with N positive below
and negative above it. Here exact rational homographic coefficient signs prove
N(A,0.99)>0, so the root has sigma>0.99, and then prove the exact a7 numerator
is negative on the entire box A in [0.6476,0.6477], sigma in [0.99,1].
"""
from pathlib import Path
import json
import sympy as sp

HERE = Path(__file__).resolve().parent
A, sigma = sp.symbols("A sigma")


def load_expr(filename: str, key: str | None = None):
    data = json.loads((HERE / filename).read_text())
    if key is not None:
        data = data[key]
    return sum(sp.Integer(c) * A**i * sigma**j for i, j, c in data["terms"]), data


N, N_DATA = load_expr("n9_core_N_terms.json")
P7, P7_DATA = load_expr("n9_a7_num_terms.json")
A_LO, A_HI = sp.Rational(1619, 2500), sp.Rational(6477, 10000)
S_LO, S_HI = sp.Rational(99, 100), sp.Rational(1)


def univariate_homographic_coefficients(poly, var, lo, hi):
    """Coefficients of (1+z)^d f((lo+hi*z)/(1+z))."""
    P = sp.Poly(poly, var, domain=sp.QQ)
    degree = P.degree()
    out = [sp.Rational(0)] * (degree + 1)
    for (i,), coeff in P.terms():
        for a in range(i + 1):
            left = coeff * sp.binomial(i, a) * lo ** (i - a) * hi**a
            for b in range(degree - i + 1):
                out[a + b] += left * sp.binomial(degree - i, b)
    return out


# N(A,0.99)>0 over the whole A interval.
coeffs_N = univariate_homographic_coefficients(N.subs(sigma, S_LO), A, A_LO, A_HI)
assert coeffs_N and all(c > 0 for c in coeffs_N)

# First transform A, retaining sigma powers; then transform sigma. This avoids
# constructing a huge symbolic bivariate substitution.
P = sp.Poly(P7, A, sigma, domain=sp.ZZ)
deg_A, deg_S = P7_DATA["degA"], P7_DATA["degS"]
mid: dict[tuple[int, int], sp.Rational] = {}
for (i, j), coeff in P.terms():
    for a in range(i + 1):
        left = coeff * sp.binomial(i, a) * A_LO ** (i - a) * A_HI**a
        for b in range(deg_A - i + 1):
            key = (a + b, j)
            mid[key] = mid.get(key, 0) + left * sp.binomial(deg_A - i, b)

out: dict[tuple[int, int], sp.Rational] = {}
for (x_power, j), coeff in mid.items():
    if coeff == 0:
        continue
    for a in range(j + 1):
        left = coeff * sp.binomial(j, a) * S_LO ** (j - a) * S_HI**a
        for b in range(deg_S - j + 1):
            key = (x_power, a + b)
            out[key] = out.get(key, 0) + left * sp.binomial(deg_S - j, b)

coeffs_P7 = [c for c in out.values() if c != 0]
assert len(coeffs_P7) == 2300
assert all(c < 0 for c in coeffs_P7)

print("[OK] N(A,0.99)>0 for A in [0.6476,0.6477].")
print("[OK] All 2300 transformed a7 coefficients are strictly negative.")
print("[OK] The no-reentry seam [0.6476,r52) is closed exactly.")
print("DONE-N9-A7-NO-REENTRY-SEAM")
