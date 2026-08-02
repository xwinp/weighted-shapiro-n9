#!/usr/bin/env python3
"""Self-contained exact reconstruction of the n=9 one-zero non-palindromic G,S system.

The older exploratory scripts loaded nonpal_G_clean.txt and nonpal_S_clean.txt
from an uncommitted scratch directory.  This script derives both polynomials
from the six term-value KKT recurrence itself.

Domain used later: 0 < D < C < 1, C+D>1, sigma>0.  On that strict domain all
cancelled denominators are nonzero, and C-D is nonzero; hence E_L=E_R=0 is
equivalent to G(C+D,CD,sigma)=S(C+D,CD,sigma)=0.
"""
from __future__ import annotations

import hashlib
import sympy as sp

C, D, sigma = sp.symbols("C D sigma")
X, Y = sp.symbols("X Y")
gap = C + D - 1

# Centre lift from the recurrence
# (a_{i-1}+a_i-1)(a_i+a_{i+1}-1)=sigma*a_i^2*(1-a_i),
# with a=(1,a2,a3,C,D,a6,a7,1).
a3 = 1-C + sigma*C**2*(1-C)/gap
a6 = 1-D + sigma*D**2*(1-D)/gap
a2 = 1-a3 + sigma*a3**2*(1-a3)/(a3+C-1)
a7 = 1-a6 + sigma*a6**2*(1-a6)/(a6+D-1)

EL = sp.cancel(a2+a3-1 - sigma*a2*(1-a2))
ER = sp.cancel(a6+a7-1 - sigma*a7*(1-a7))


def primitive_symmetric_factor(expr: sp.Expr, divide_cd: bool) -> sp.Poly:
    num, den = sp.fraction(sp.cancel(expr))
    num_poly = sp.Poly(num, C, D, sigma, domain=sp.ZZ)
    if divide_cd:
        num_poly = num_poly.exquo(sp.Poly(C-D, C, D, sigma, domain=sp.ZZ))
    assert sp.expand(num_poly.as_expr()-num_poly.as_expr().xreplace({C:D,D:C})) == 0
    sym, rem, generators = sp.symmetrize(num_poly.as_expr(), (C,D), formal=True)
    assert rem == 0
    sub = {generators[0][0]:X, generators[1][0]:Y}
    P = sp.Poly(sp.expand(sym.xreplace(sub)), X, Y, sigma, domain=sp.ZZ)
    _, P = sp.polys.polytools.primitive(P)
    if P.LC() < 0:
        P = -P
    return P

G = primitive_symmetric_factor(EL-ER, divide_cd=True)
S = primitive_symmetric_factor(EL+ER, divide_cd=False)

assert G.total_degree() == 20 and len(G.terms()) == 163
assert S.total_degree() == 21 and len(S.terms()) == 196
assert G.degree(X) == 11 and G.degree(Y) == 7 and G.degree(sigma) == 7
assert S.degree(X) == 12 and S.degree(Y) == 8 and S.degree(sigma) == 7
assert sp.gcd(G,S).total_degree() == 0

# Exact back-substitution checks.
Gcd = sp.Poly(G.as_expr().subs({X:C+D,Y:C*D}), C,D,sigma, domain=sp.ZZ)
Scd = sp.Poly(S.as_expr().subs({X:C+D,Y:C*D}), C,D,sigma, domain=sp.ZZ)
num_diff = sp.Poly(sp.fraction(sp.cancel(EL-ER))[0], C,D,sigma, domain=sp.ZZ)
num_sum  = sp.Poly(sp.fraction(sp.cancel(EL+ER))[0], C,D,sigma, domain=sp.ZZ)

qG, remG = sp.div(num_diff, sp.Poly((C-D)*Gcd.as_expr(), C,D,sigma, domain=sp.ZZ))
qS, remS = sp.div(num_sum, Scd)
assert remG.is_zero and qG.total_degree() == 0
assert remS.is_zero and qS.total_degree() == 0

# Stable text hashes make future comparisons easy without external scratch files.
def digest(P: sp.Poly) -> str:
    return hashlib.sha256(str(P.as_expr()).encode("utf-8")).hexdigest()

print(f"[OK] G: degree={G.total_degree()}, terms={len(G.terms())}, SHA256={digest(G)}")
print(f"[OK] S: degree={S.total_degree()}, terms={len(S.terms())}, SHA256={digest(S)}")
print(f"[OK] numerator(EL-ER) = {qG.as_expr()}*(C-D)*G(C+D,CD,sigma)")
print(f"[OK] numerator(EL+ER) = {qS.as_expr()}*S(C+D,CD,sigma)")
print("[OK] gcd(G,S)=1")
print("DONE")
