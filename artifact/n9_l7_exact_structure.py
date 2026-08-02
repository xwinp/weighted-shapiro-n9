#!/usr/bin/env python3
"""Exact algebraic structure for the n=9, L=7 face.

This script corrects the older exploratory L=7 recovery formulas and proves:
  1. the stationary elimination has TWO components, E=0 and R=0;
  2. on the R-component, the P=9 crossing polynomial is the degree-45 Psi_45;
  3. Psi_45 is squarefree, irreducible mod 11, and has exactly two roots in (0,1);
  4. the E-component reduces to an explicit quadratic in k, with a narrow
     admissible real window bounded by roots of D(w) and C(w).

The separate Hessian-principal-minor derivation excluding the E-component as a
local minimum is certified by n9_l7_e_saddle.py together with
n9_l7_e_window_complete.py; this file focuses on the exact
stationary/crossing algebra and endpoint isolation.
"""
from __future__ import annotations

import sympy as sp

r, u, b, y = sp.symbols("r u b y")

# Correct L=7 recovery, with unnormalised weights (r:1), x0=x2=0,
# x1=1, x3=u, x8=1/u, x4=b/u, x5=c/u, x6=d/u, x7=e/u.
c = u**3 - r*b
d = u**4/r - r*c
D2 = u**8/(u**4 + r**3*b)  # r*d+e
e = sp.cancel(D2 - r*d)
D3 = sp.cancel(r*e + 1)

# Remaining two active KKT equations.
ED = sp.together(1/D3 - b*r**2/u**8 - r*c/D2**2)
EE = sp.together(1/r - c/D2**2 - r*d/D3**2)
nD = sp.Poly(sp.factor(sp.fraction(ED)[0]), b, r, u, domain=sp.ZZ)
nE = sp.Poly(sp.factor(sp.fraction(EE)[0]), b, r, u, domain=sp.ZZ)

E = (
    r**5*u**11 + r**4*u**16 - 2*r**4*u**7 - 2*r**3*u**12
    + r**3*u**3 + r**2*u**8 - 2*r*u**4 + 1
)
R = (
    r**8*u**6 + r**7*u**11 + 2*r**5*u**3 + 6*r**4*u**8
    + 2*r**3*u**13 + 4*r**3*u**4 - r**2*u**18 + r**2
    - 4*r*u**14 + r*u**5 - 2*u**10
)

res_b = sp.Poly(sp.resultant(nD.as_expr(), nE.as_expr(), b), r, u, domain=sp.ZZ)
target_res = sp.Poly(-r**105*u**110*E**2*R, r, u, domain=sp.ZZ)
assert res_b == target_res
print("[OK] Res_b(nD,nE) = -r^105 u^110 E(r,u)^2 R(r,u)")

# On R=0, introduce y = r*b/u^4 (one of the stationary term values).
A = r**3*u**4*y**2 - r**3*u**3*y + r**2*y**2 + 2*r*u**4*y - r*u**3 + y
B = (
    r**6*u**5*y**3 - 2*r**6*u**4*y**2 + r**6*u**3*y
    + 2*r**4*u**5*y**2 - 3*r**4*u**4*y + r**4*u**3
    - r**3*u*y**2 + r**3*y - r**2*u**5*y + r**2*u**4
    - r*u*y + r - u**5
)
# P=9, using P=(1+r)(3/u+2y+2T5) on the term-symmetric R branch.
C9 = -2*r**3*u*y**2 + 2*r**3*y - 2*r**2*u*y**2 + 2*r**2*y + 5*r - 9*u + 5

res_AB = sp.factor(sp.resultant(A, B, y))
assert sp.expand(res_AB - r**7*u**4*R) == 0
print("[OK] Res_y(A,B) = r^7 u^4 R(r,u)")


def nonmonomial_factor(expr: sp.Expr, min_u_degree: int = 1) -> sp.Expr:
    factors = sp.factor_list(sp.Poly(expr, r, u, domain=sp.ZZ).as_expr())[1]
    candidates = [f for f, _ in factors if sp.degree(f, r) > 0 and sp.degree(f, u) >= min_u_degree]
    if not candidates:
        raise AssertionError("no non-monomial factor")
    return max(candidates, key=lambda f: (sp.degree(f, u), sp.degree(f, r)))

K1 = nonmonomial_factor(sp.resultant(A, C9, y))
K2 = nonmonomial_factor(sp.resultant(B, C9, y))
Res1 = sp.Poly(sp.resultant(R, K1, u), r, domain=sp.ZZ)
Res2 = sp.Poly(sp.resultant(R, K2, u), r, domain=sp.ZZ)
GCD = sp.gcd(Res1, Res2)

# Strip the harmless r^2 factor and normalise primitive sign.
Psi = GCD.exquo(sp.Poly(r**2, r, domain=sp.ZZ))
_, Psi = sp.polys.polytools.primitive(Psi)
if Psi.LC() < 0:
    Psi = -Psi
assert Psi.degree() == 45
# Cross-check the fast cached coefficient record used by the companion verifiers.
import os, sys
sys.path.insert(0, os.path.dirname(__file__))
from n9_l7_cached_data import PSI_COEFFS
assert [int(c0) for c0 in Psi.all_coeffs()] == PSI_COEFFS
assert sp.gcd(Psi, Psi.diff()).degree() == 0
print("[OK] gcd(Res_u(R,K1),Res_u(R,K2)) = r^2 Psi_45(r)")
print("[OK] Psi_45 is squarefree")

# Finite-field irreducibility certificate.
fac11 = sp.factor_list(Psi, modulus=11)[1]
assert len(fac11) == 1 and fac11[0][0].degree() == 45 and fac11[0][1] == 1
print("[OK] Psi_45 mod 11 is irreducible; hence Psi_45 is irreducible over Q")

# Exact Sturm counts, using one shared Sturm chain (much faster than
# recomputing a chain in every count_roots call).
sturm_chain = sp.sturm(Psi.as_expr(), r)
def sign_variations_at(x):
    signs = []
    for f in sturm_chain:
        val = sp.Poly(f, r, domain=sp.QQ).eval(x)
        signs.append(sp.sign(val))
    signs = [z for z in signs if z != 0]
    return sum(signs[i] != signs[i+1] for i in range(len(signs)-1))
def roots_between(a, b):
    return sign_variations_at(a) - sign_variations_at(b)
assert roots_between(0, 1) == 2
assert roots_between(0, sp.Rational(1, 10)) == 1
assert roots_between(sp.Rational(1, 10), sp.Rational(3, 4)) == 0
assert roots_between(sp.Rational(3, 4), 1) == 1

rlo1, rhi1 = sp.Rational(76501479650, 10**12), sp.Rational(76501479651, 10**12)
rlo2, rhi2 = sp.Rational(766428301757, 10**12), sp.Rational(766428301758, 10**12)
for lo, hi in ((rlo1, rhi1), (rlo2, rhi2)):
    assert roots_between(lo, hi) == 1
    assert sp.sign(Psi.eval(lo)) != sp.sign(Psi.eval(hi))

print("[OK] Psi_45 has exactly two roots in (0,1):")
print(f"     r_- in ({float(rlo1):.13f}, {float(rhi1):.13f})")
print(f"     r_+ in ({float(rlo2):.13f}, {float(rhi2):.13f})")
print("     p=r/(1+r) intervals:")
print(f"     p_- in ({float(rlo1/(1+rlo1)):.15f}, {float(rhi1/(1+rhi1)):.15f})")
print(f"     p_+ in ({float(rlo2/(1+rlo2)):.15f}, {float(rhi2/(1+rhi2)):.15f})")

# E-component in w=r*u^4, v=u^9, k=r*b/u^3.
w, v, k = sp.symbols("w v k")
Aw = w**4 - 2*w**3 + w**2 - 2*w + 1
Cw = w**3 - 2*w**2 - w + 1
Dw = w**5 - 4*w**4 + 8*w**3 - 12*w**2 + 12*w - 4
Ewv = v*Aw + w**3*(w-1)**2
Fwk = Aw**2*k**2 - w*(w**3-4*w+2)*Aw*k + w**2*(w-1)**2*Cw
assert sp.factor(sp.discriminant(Fwk, k)) == w**3*Aw**2*Dw
print("[OK] E-component: v*A(w)+w^3(w-1)^2=0")
print("[OK] its k-lifts satisfy F(w,k)=0 with discriminant w^3 A(w)^2 D(w)")

# Exact involution: the second quadratic root is k*=u*e/r.
vE = -w**3*(w-1)**2/Aw
delta = v/w - w*(1-k)
D2wv = v**2/(v+k*w**2)
eps = sp.factor(D2wv - w*delta)
kstar = sp.factor(eps/w)
Sum = w*(w**3-4*w+2)/Aw
Prod = w**2*(w-1)**2*Cw/Aw**2
for expr in (kstar.subs(v, vE) - (Sum-k), k*kstar.subs(v, vE) - Prod):
    num = sp.fraction(sp.together(expr))[0]
    rem = sp.Poly(num, k, domain=sp.QQ.frac_field(w)).rem(
        sp.Poly(Fwk, k, domain=sp.QQ.frac_field(w))
    )
    assert rem.is_zero
print("[OK] E-lift involution: k+k*=w(w^3-4w+2)/A, kk*=w^2(w-1)^2 C/A^2")

# Narrow real/admissible window endpoints used by the saddle analysis.
ID = (sp.Rational(5538284932, 10**10), sp.Rational(5538284933, 10**10))
IC = (sp.Rational(5549581320, 10**10), sp.Rational(5549581321, 10**10))
PD, PC = sp.Poly(Dw, w), sp.Poly(Cw, w)
assert PD.count_roots(*ID) == 1
assert PC.count_roots(*IC) == 1
assert ID[1] < IC[0]
assert sp.sign(PD.eval(ID[0])) < 0 < sp.sign(PD.eval(ID[1]))
assert sp.sign(PC.eval(IC[0])) > 0 > sp.sign(PC.eval(IC[1]))
print("[OK] E real-positive window is bounded by")
print(f"     w_D in ({float(ID[0]):.10f}, {float(ID[1]):.10f})")
print(f"     w_C in ({float(IC[0]):.10f}, {float(IC[1]):.10f})")

print("DONE")
