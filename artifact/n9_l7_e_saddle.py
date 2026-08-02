#!/usr/bin/env python3
"""Exact saddle certificate for the omitted E-component of the n=9, L=7 face.

The stationary elimination has an E=0 component with two conjugate positive
lifts.  This script constructs the middle 4x4 principal minor of the Hessian in
logarithmic active coordinates (log x4,...,log x7), reduces it in the quadratic
coordinate ring F(w,k)=0, and proves that it is strictly negative throughout
the entire real-positive E window.  Hence neither E lift is a local minimum.
"""
from __future__ import annotations

import sympy as sp
from sympy.polys.matrices import DomainMatrix

w, v, k = sp.symbols("w v k")
A = w**4 - 2*w**3 + w**2 - 2*w + 1
C = w**3 - 2*w**2 - w + 1
D = w**5 - 4*w**4 + 8*w**3 - 12*w**2 + 12*w - 4
G = w**3 - w**2 + 2*w - 1
H = 3*w**5 - 9*w**4 + 9*w**3 + 3*w**2 - 3*w + 1

# E=0 gives v=-w^3(w-1)^2/A.  The two positive lifts are the roots of F.
vE = -w**3*(w - 1)**2/A
F = A**2*k**2 - w*(w**3 - 4*w + 2)*A*k + w**2*(w - 1)**2*C
ks = w*(w**3 - 4*w + 2)/A - k  # conjugate lift k*=u e/r

# Build u times the log-Hessian.  Every active summand is (1/u) times a
# rational function of (w,v,k), so this positive common factor does not affect
# the determinant sign.  Variable order: x4,x5,x6,x7.
M = [[sp.S.Zero for _ in range(4)] for __ in range(4)]

def add_term(indices, roles, f, alpha, beta):
    """Add L_i L_j of f=x_num/(a+b), alpha=a/(a+b), beta=b/(a+b)."""
    def coeff(ra, rb):
        if ra == rb == "n":
            return sp.S.One
        if {ra, rb} == {"n", "a"}:
            return -alpha
        if {ra, rb} == {"n", "b"}:
            return -beta
        if ra == rb == "a":
            return alpha*(alpha-beta)
        if ra == rb == "b":
            return beta*(beta-alpha)
        if {ra, rb} == {"a", "b"}:
            return 2*alpha*beta
        return sp.S.Zero
    for ia, ra in zip(indices, roles):
        if ia is None:
            continue
        for ib, rb in zip(indices, roles):
            if ib is None:
                continue
            M[ia][ib] += f*coeff(ra, rb)

# i=3 term: denominator variables x4,x5.
add_term([None, 0, 1], ["n", "a", "b"], 1, k, 1-k)
# i=4 term: numerator x4, denominator x5,x6.
a4 = w**2*(1-k)/v
add_term([0, 1, 2], ["n", "a", "b"], k, a4, 1-a4)
# i=5 term: numerator x5, denominator x6,x7.
f5 = (1-k)*(v+k*w**2)/v
a5 = (v-w**2*(1-k))*(v+k*w**2)/v**2
add_term([1, 2, 3], ["n", "a", "b"], f5, a5, 1-a5)
# i=6 term: numerator x6, denominator x7,x8.
delta = v/w-w*(1-k)
f6 = delta*v/(v+w**2*ks)
a6 = w**2*ks/(v+w**2*ks)
add_term([2, 3, None], ["n", "a", "b"], f6, a6, 1-a6)
# i=7 term: numerator x7; its denominator contains no middle variable.
add_term([3, None, None], ["n", "a", "b"], ks, 1, 0)

ME = [[sp.cancel(z.subs(v, vE)) for z in row] for row in M]
K = sp.QQ.frac_field(w, k)
DM = DomainMatrix([[K.from_sympy(z) for z in row] for row in ME], (4, 4), K)
det_expr = sp.cancel(DM.det().as_expr())
num, den = sp.fraction(det_expr)

# Reduce the rational function, not numerator and denominator separately, in
# QQ(w)[k]/(F).  Since F is quadratic, invert den modulo F exactly.
K0 = sp.QQ.frac_field(w)
PF = sp.Poly(F, k, domain=K0)
Pn = sp.Poly(num, k, domain=K0).rem(PF)
Pd = sp.Poly(den, k, domain=K0).rem(PF)
assert sp.gcd(Pd, PF).degree() == 0
reduced = (Pn*sp.invert(Pd, PF)).rem(PF)
assert reduced.degree() == 0
minor = sp.factor(reduced.as_expr())
target = -C**2*G**2*D*H/(w*(w-1)*A**5)
assert sp.cancel(minor-target) == 0
print("[OK] In QQ(w)[k]/(F), the 4x4 log-Hessian principal minor is")
print("     -C(w)^2 G(w)^2 D(w) H(w) / [w(w-1)A(w)^5]")
print("     (the same value for both conjugate E lifts)")

# Exact real-positive E window: w_D < w < w_C.
ID = (sp.Rational(5538284932, 10**10), sp.Rational(5538284933, 10**10))
IC = (sp.Rational(5549581320, 10**10), sp.Rational(5549581321, 10**10))
J = (ID[0], IC[1])
polys = {"A": A, "C": C, "D": D, "G": G, "H": H}
P = {name: sp.Poly(expr, w, domain=sp.ZZ) for name, expr in polys.items()}

assert P["D"].count_roots(*ID) == 1
assert P["C"].count_roots(*IC) == 1
assert P["D"].count_roots(*J) == 1
assert P["C"].count_roots(*J) == 1
for name in ("A", "G", "H"):
    assert P[name].count_roots(*J) == 0

# Signs on the open interval between the two isolated endpoint roots.
mid = sp.Rational(554, 1000)
assert P["A"].eval(mid) < 0
assert P["C"].eval(mid) > 0
assert P["D"].eval(mid) > 0
assert P["G"].eval(mid) != 0
assert P["H"].eval(mid) > 0
assert 0 < J[0] < J[1] < 1

# w>0, w-1<0, A<0 => w(w-1)A^5>0.  The numerator factors other
# than the leading minus sign are strictly positive on the admissible window.
print("[OK] Sturm/sign certificate on the full E window:")
print(f"     w_D in ({float(ID[0]):.10f}, {float(ID[1]):.10f})")
print(f"     w_C in ({float(IC[0]):.10f}, {float(IC[1]):.10f})")
print("     A<0, C>0, D>0, G!=0, H>0, 0<w<1")
print("[OK] The principal minor is strictly negative; every E stationary lift is a saddle")
print("DONE")
