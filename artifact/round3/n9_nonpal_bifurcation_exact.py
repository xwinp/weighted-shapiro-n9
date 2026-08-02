#!/usr/bin/env python3
"""Exact lower-end bifurcation certificate for the n=9 L=9 non-palindromic arc.

At the palindromic locus xi=0, substitute
  C=D=(1+v)/2, sigma=4*tau*v/(1-v^2)
into the self-contained G,S equations.  After removing the endpoint factor v^5,
the resultant in v is exactly const*tau^23*(tau-1)^14*T17(tau).
The degree-17 factor has two roots in (0,1), but the linear subresultant proves
that only the first has an admissible positive v lift; the second lift has v<0.
"""
from __future__ import annotations

from fractions import Fraction
import sys
from pathlib import Path
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import n9_nonpal_GS_reconstruction as gs

v, tau = sp.symbols("v tau")
X0 = 1+v
Y0 = (1+v)**2/4
sig0 = 4*tau*v/(1-v**2)

def numerator_poly(P):
    expr = P.as_expr().subs({gs.X:X0, gs.Y:Y0, gs.sigma:sig0})
    return sp.Poly(sp.fraction(sp.cancel(expr))[0], v, tau, domain=sp.ZZ)

G0 = numerator_poly(gs.G)
S0 = numerator_poly(gs.S)
g = sp.gcd(G0,S0)
assert g == sp.Poly(v**5,v,tau,domain=sp.ZZ)
Gq, Sq = G0.exquo(g), S0.exquo(g)

R = sp.Poly(sp.resultant(Gq.as_expr(),Sq.as_expr(),v),tau,domain=sp.ZZ)
T17 = sp.Poly(
    384*tau**17 - 3328*tau**16 + 13600*tau**15 - 34048*tau**14
    + 59272*tau**13 - 81368*tau**12 + 103840*tau**11
    - 133680*tau**10 + 158640*tau**9 - 154708*tau**8
    + 118136*tau**7 - 69164*tau**6 + 29754*tau**5
    - 8698*tau**4 + 1310*tau**3 + 152*tau**2 - 94*tau + 13,
    tau, domain=sp.ZZ,
)
target = sp.Poly(2**44*tau**23*(tau-1)**14*T17.as_expr(),tau,domain=sp.ZZ)
assert R == target
assert sp.gcd(T17,T17.diff()).degree()==0
assert T17.count_roots(0,1)==2
print("[OK] Res_v(G/v^5,S/v^5)=2^44 tau^23(tau-1)^14 T17(tau)")
print("[OK] T17 is squarefree and has exactly two roots in (0,1)")

I1=(sp.Rational(8493782686705,10**13),sp.Rational(8493782686706,10**13))
I2=(sp.Rational(9307794484358,10**13),sp.Rational(9307794484359,10**13))
for I in (I1,I2):
    assert T17.count_roots(*I)==1
    assert sp.sign(T17.eval(I[0])) != sp.sign(T17.eval(I[1]))
print(f"[OK] tau_* in ({float(I1[0]):.13f}, {float(I1[1]):.13f})")
print(f"[OK] second algebraic root in ({float(I2[0]):.13f}, {float(I2[1]):.13f})")

# Last nonconstant subresultant is linear in v on T17=0.
subs=sp.subresultants(Gq.as_expr(),Sq.as_expr(),v)
Lraw=sp.Poly(subs[-2],v,tau,domain=sp.ZZ)
pref=sp.Poly(2**31*tau**15*(tau-1)**11,v,tau,domain=sp.ZZ)
L=Lraw.exquo(pref)
assert L.degree(v)==1
Lv=sp.Poly(L.as_expr(),v,domain=sp.ZZ[tau])
av=sp.Poly(Lv.coeff_monomial(v),tau,domain=sp.ZZ)
bv=sp.Poly(Lv.coeff_monomial(1),tau,domain=sp.ZZ)

# Exact rational Horner intervals.
def add(I,J): return I[0]+J[0],I[1]+J[1]
def mul(I,J):
    vals=(I[0]*J[0],I[0]*J[1],I[1]*J[0],I[1]*J[1])
    return min(vals),max(vals)
def peval(P,I):
    out=(Fraction(0),Fraction(0))
    for c in P.all_coeffs():
        cc=Fraction(int(c))
        out=add(mul(out,I),(cc,cc))
    return out
def quotient_minus_b_over_a(I):
    IF=(Fraction(I[0].p),Fraction(I[1].p)) if False else (Fraction(int(I[0].p),int(I[0].q)),Fraction(int(I[1].p),int(I[1].q)))
    ai,bi=peval(av,IF),peval(bv,IF)
    assert not (ai[0]<=0<=ai[1])
    vals=[-x/y for x in bi for y in ai]
    return min(vals),max(vals)

V1=quotient_minus_b_over_a(I1)
V2=quotient_minus_b_over_a(I2)
assert V1[0]>0 and V1[1]<1
assert V2[1]<0
print(f"[OK] relevant lift v_* in ({float(V1[0]):.15f}, {float(V1[1]):.15f})")
print(f"[OK] the second T17 root has v in ({float(V2[0]):.6f}, {float(V2[1]):.6f}) < 0")
print("[OK] Therefore tau_* is the unique admissible palindromic bifurcation root")
print("DONE")
