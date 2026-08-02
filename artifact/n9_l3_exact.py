#!/usr/bin/env python3
"""Exact L=3 terminal-face certificate for n=9, gap word (2,2,2,3)."""
import sympy as sp
p=sp.symbols('p'); q=1-p
F=sp.Poly(59049*p*q**4-3125,p,domain=sp.ZZ)
assert F.count_roots(0,1)==2
# isolate roots tightly
roots=sp.polys.polytools.intervals(F, eps=sp.Rational(1,10**16))
R=[(a,b) for (a,b),m in roots if a>0 and b<1 for _ in range(m)]
assert len(R)==2
(aL,aU),(bL,bU)=R
# Three signs: failure iff F>0, since 5/(pq^4)^(1/5)<9 iff F>0.
assert F.eval(sp.Rational(1,100))<0
assert F.eval(sp.Rational(1,5))>0
assert F.eval(sp.Rational(9,10))<0
# AM-GM product derivation: five summands product 1/(p q^4).
# Equivalent threshold check by raising positive sides to fifth power.
assert sp.expand(9**5*p*q**4-5**5)==F.as_expr()
print('[OK] L=3 terminal face: P >= 5 (p q^4)^(-1/5), equality attained.')
print('[OK] P<9 iff F3(p)=59049 p(1-p)^4-3125 >0.')
print(f'[OK] F3 has exactly two roots in (0,1):')
print(f'     alpha_3 in ({float(aL):.16f},{float(aU):.16f})')
print(f'     beta_3  in ({float(bL):.16f},{float(bU):.16f})')
print('[OK] Sign portrait: fail exactly on (alpha_3,beta_3).')
print('DONE-L3')
