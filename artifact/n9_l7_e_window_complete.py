#!/usr/bin/env python3
"""Exact global containment certificate for the positive L=7 E component.

This supplements n9_l7_e_saddle.py by proving that every real-positive lift
lies in the single window bounded by the positive roots w_D and w_C used by
that saddle script.
"""
import sympy as sp

w = sp.symbols("w")
A = sp.Poly(w**4 - 2*w**3 + w**2 - 2*w + 1, w, domain=sp.ZZ)
C = sp.Poly(w**3 - 2*w**2 - w + 1, w, domain=sp.ZZ)
D = sp.Poly(w**5 - 4*w**4 + 8*w**3 - 12*w**2 + 12*w - 4, w, domain=sp.ZZ)
J = sp.Poly(w**3 - 4*w + 2, w, domain=sp.ZZ)

I_A1 = (sp.Rational(5310, 10000), sp.Rational(5311, 10000))
I_D = (sp.Rational(5538284932, 10**10), sp.Rational(5538284933, 10**10))
I_C1 = (sp.Rational(5549581320, 10**10), sp.Rational(5549581321, 10**10))
I_A2 = (sp.Rational(18832, 10000), sp.Rational(18833, 10000))
I_C2 = (sp.Rational(22469, 10000), sp.Rational(22470, 10000))

assert A.count_roots(0, sp.oo) == 2
assert A.count_roots(*I_A1) == A.count_roots(*I_A2) == 1
assert D.count_roots(0, sp.oo) == 1 and D.count_roots(*I_D) == 1
assert C.count_roots(0, sp.oo) == 2
assert C.count_roots(*I_C1) == C.count_roots(*I_C2) == 1
assert I_A1[1] < I_D[0] < I_D[1] < I_C1[0] < I_C1[1] < I_A2[0] < I_A2[1] < I_C2[0]

# Necessary conditions for a real-positive E lift:
# v=-w^3(w-1)^2/A(w)>0          => A(w)<0;
# discriminant w^3*A(w)^2*D(w)>=0 => D(w)>=0;
# product of k-roots
#   k*k*=w^2(w-1)^2*C(w)/A(w)^2>0 => C(w)>0.
# The global Sturm portraits above force I_D.right < w < I_C1.left.
assert A.eval(1) < 0 < A.eval(2)
assert D.eval(0) < 0 < D.eval(1)
assert C.eval(0) > 0 > C.eval(1) and C.eval(3) > 0

# The sum of the two k-roots is positive in that interval as well:
# k+k*=w*J(w)/A(w), and J/A>0 there.
assert J.count_roots(I_D[0], I_C1[1]) == 0
assert J.eval(sp.Rational(554, 1000)) < 0

print("[OK] Every real-positive E lift lies in w_D<w<w_C.")
print(f"[OK] w_D in {I_D}; w_C in {I_C1}.")
print("DONE-N9-L7-E-WINDOW-COMPLETE")
