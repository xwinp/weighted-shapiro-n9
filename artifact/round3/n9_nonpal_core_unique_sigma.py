#!/usr/bin/env python3
"""Exact Descartes/Bernstein certificate for the n=9 non-palindromic core.

Let N(A,sigma) be the irreducible one-sided non-palindromic closure factor.
After sigma=y/(1+y), M(A,y)=(1+y)^52 N(A,y/(1+y)).
This script proves the y-coefficients have a single moving sign frontier:
  c_0,...,c_32 > 0 on 0<A<1;
  c_33 has two simple roots r33a<r33b and signs +,-,+;
  c_j (34<=j<=52) has one simple root r_j and signs -,+;
  r33a<r33b<r34<...<r52.
Thus M has exactly one sign change for 0<A<r52 and none for A>=r52.
Since N(A,0)=1-A>0 and c52=N(A,1)<0 before r52, N(A,.) has
exactly one root in (0,1) for 0<A<r52, and none for r52<=A<1.
At the unique root M_y<0 by a degree comparison, hence it is simple.
"""
from __future__ import annotations
import sympy as sp
from pathlib import Path
from sympy.polys.domains import ZZ

HERE=Path(__file__).resolve().parent
A, sigma, y, x = sp.symbols("A sigma y x")
N = sp.Poly(sp.sympify(open(HERE/'n9_left_closure_core.txt', encoding='utf-8').read(), locals={'A':A,'s':sigma}), A, sigma, domain=sp.ZZ)
assert N.degree(A) == 56 and N.degree(sigma) == 52 and len(N.terms()) == 1107
assert sp.factor(N.as_expr().subs(sigma, 0)) == 1-A

# Exact binomial transform for M=(1+y)^52 N(A,y/(1+y)), avoiding a huge rational simplify.
Ns = sp.Poly(N.as_expr(), sigma, domain=ZZ.poly_ring(A))
ncoeff = list(reversed(Ns.rep.to_list()))  # low-to-high sigma coefficients in ZZ[A]
coeff = []
for k in range(53):
    ck = 0
    for j in range(k+1):
        if j < len(ncoeff):
            ck += ncoeff[j].as_expr()*sp.binomial(52-j,k-j)
    coeff.append(sp.Poly(ck,A,domain=sp.ZZ))
assert len(coeff)==53
assert coeff[0] == sp.Poly(1-A,A,domain=sp.ZZ)
assert coeff[52] == sp.Poly(N.as_expr().subs(sigma,1),A,domain=sp.ZZ)

# Rational isolating brackets, found by a preliminary scan and certified below.
brackets = {
 33: [(sp.Rational(83,2000), sp.Rational(26,625)),
      (sp.Rational(981,5000), sp.Rational(1963,10000))],
 34: [(sp.Rational(201,625), sp.Rational(3217,10000))],
 35: [(sp.Rational(3909,10000), sp.Rational(391,1000))],
 36: [(sp.Rational(551,1250), sp.Rational(4409,10000))],
 37: [(sp.Rational(599,1250), sp.Rational(4793,10000))],
 38: [(sp.Rational(5097,10000), sp.Rational(2549,5000))],
 39: [(sp.Rational(5343,10000), sp.Rational(334,625))],
 40: [(sp.Rational(1109,2000), sp.Rational(2773,5000))],
 41: [(sp.Rational(5711,10000), sp.Rational(357,625))],
 42: [(sp.Rational(731,1250), sp.Rational(5849,10000))],
 43: [(sp.Rational(1491,2500), sp.Rational(1193,2000))],
 44: [(sp.Rational(6061,10000), sp.Rational(3031,5000))],
 45: [(sp.Rational(6143,10000), sp.Rational(384,625))],
 46: [(sp.Rational(1553,2500), sp.Rational(6213,10000))],
 47: [(sp.Rational(392,625), sp.Rational(6273,10000))],
 48: [(sp.Rational(1581,2500), sp.Rational(253,400))],
 49: [(sp.Rational(6369,10000), sp.Rational(637,1000))],
 50: [(sp.Rational(6409,10000), sp.Rational(641,1000))],
 51: [(sp.Rational(1289,2000), sp.Rational(3223,5000))],
 52: [(sp.Rational(1619,2500), sp.Rational(6477,10000))],
}


def transformed_coefficients(P: sp.Poly, lo: sp.Rational, hi: sp.Rational):
    """Coefficients of (1+x)^d P((lo+hi*x)/(1+x)), computed directly."""
    import math
    d=P.degree(); pp=[sp.Rational(0)]*(d+1)
    for (i,),c in P.terms(): pp[i]=sp.Rational(c)
    out=[sp.Rational(0)]*(d+1)
    for i,p in enumerate(pp):
        if not p: continue
        for a in range(i+1):
            fa=sp.binomial(i,a)*lo**(i-a)*hi**a
            if not fa: continue
            for b in range(d-i+1):
                out[a+b] += p*fa*sp.binomial(d-i,b)
    return out

def fixed_sign(P: sp.Poly, lo: sp.Rational, hi: sp.Rational, sign: int) -> bool:
    
    cs=transformed_coefficients(P,lo,hi)
    return all(sign*c>=0 for c in cs) and any(sign*c>0 for c in cs)

# c_0,...,c_32 are globally positive.
for j in range(33):
    assert fixed_sign(coeff[j], sp.Rational(0), sp.Rational(1), +1), j

# Root brackets are disjoint and strictly ordered.
ordered = [brackets[33][0], brackets[33][1]] + [brackets[j][0] for j in range(34,53)]
for (lo1,hi1),(lo2,hi2) in zip(ordered, ordered[1:]):
    assert hi1 < lo2

# c_33: exactly two roots and signs +,-,+.
P33 = coeff[33]
(b1,b2) = brackets[33]
assert fixed_sign(P33, 0, b1[0], +1)
assert fixed_sign(P33, b1[1], b2[0], -1)
assert fixed_sign(P33, b2[1], 1, +1)

# c_34,...,c_52: one root each, signs - then +.
for j in range(34,53):
    P = coeff[j]; (lo,hi) = brackets[j][0]
    assert fixed_sign(P, 0, lo, -1), j
    assert fixed_sign(P, hi, 1, +1), j

# In particular r52 lies in this exact bracket and is > D_infty.
r52_lo,r52_hi = brackets[52][0]
assert sp.Rational(181,500) < r52_lo

print('[OK] M(A,y) has one coefficient sign frontier on 0<A<1.')
print('[OK] c33 sign-transition brackets:', brackets[33])
print('[OK] c34..c52 sign-transition brackets are strictly ordered; final bracket', brackets[52][0])
print('[OK] For 0<A<r52: exactly one sigma-root in (0,1), simple with N_sigma<0.')
print('[OK] For r52<=A<1: no sigma-root in (0,1).')
print('DONE-N9-NONPAL-UNIQUE-SIGMA')
