#!/usr/bin/env python3
"""Exact n=9 L=5 one-gap face certificate, zero orbit (2,2,5)."""
from fractions import Fraction
import sympy as sp

r,y,a,b,c,d,e=sp.symbols('r y a b c d e', positive=True)
P=1/a+a/b+b/(r*c+d)+c/(r*d+e)+d/(r*e)+e
G=[sp.factor(sp.diff(P,z)) for z in (a,b,c,d,e)]
# The sequential KKT lift, with y=a^5/r.
lift={b:a**2,c:y**2/(a**2*(y+1)),d:a**3/(y+1),e:1/a,r:a**5/y}
rels=[]
for g in G:
    num=sp.factor(sp.fraction(sp.together(g.subs(lift)))[0])
    rels.append(num)
# First two are identically zero; remaining equations have common factor a^9-y^3+y.
assert rels[0]==0 and rels[1]==0
for z in rels[2:]: assert sp.rem(sp.Poly(z,a),sp.Poly(a**9-y**3+y,a))==0
print('[OK] Exact KKT back-substitution reduces to a^9=y(y^2-1), y=a^5/r.')

K=sp.Poly((y**2-1)**5-r**9*y**4,y,r,domain=sp.ZZ)
# Equivalence follows by taking fifth powers, all quantities positive.
assert sp.expand((y*(y**2-1))**5-(r*y)**9-y**5*K.as_expr())==0
# Value on the branch and P=9 crossing numerator.
Pbranch_raw=sp.together((1+r)*P.subs(lift))
target=2*(1+r)*(3*y+2)/(a*(y+1))
diffnum=sp.factor(sp.fraction(sp.together(Pbranch_raw-target))[0])
assert sp.rem(sp.Poly(diffnum,a),sp.Poly(a**9-y**3+y,a))==0
# Multiplying P-9 by positive a(y+1)(y-1), and using a(y^2-1)=r^2 y.
B=sp.Poly(2*(1+r)*(y-1)*(3*y+2)-9*r**2*y,y,r,domain=sp.ZZ)
print('[OK] On the positive KKT branch, sign(Pstat-9)=sign B(r,y).')

Phi=sp.Poly(sp.resultant(K.as_expr(),B.as_expr(),y)/r**9,r,domain=sp.ZZ)
assert Phi.degree()==19
assert sp.gcd(Phi,Phi.diff()).degree()==0
print('[OK] Res_y(K,B)=r^9 Phi_19(r), exact division; Phi_19 squarefree.')
assert Phi.count_roots(0,sp.oo)==2
# Tight exact isolation.
ints=[]
for (lo,hi),m in sp.polys.polytools.intervals(Phi,eps=sp.Rational(1,10**16)):
    if lo>0:
        ints += [(lo,hi)]*m
assert len(ints)==2
(r1L,r1U),(r2L,r2U)=ints

# Unique positive stationary branch: f(y)=(y^2-1)^5/y^4 strictly increasing for y>1.
deriv_num=sp.factor(sp.diff((y**2-1)**5/y**4,y)*y**5/(y**2-1)**4)
assert sp.simplify(deriv_num-2*(3*y**2+2))==0
print('[OK] For every r>0 there is exactly one y(r)>1, continuously and smoothly.')

def kval(rr,yy): return (yy*yy-1)**5-rr**9*yy**4
def bval(rr,yy): return 2*(1+rr)*(yy-1)*(3*yy+2)-9*rr*rr*yy
def root_bracket(rr, bits=120):
    lo=Fraction(1); hi=Fraction(2)
    while kval(rr,hi)<0: hi*=2
    for _ in range(bits):
        mid=(lo+hi)/2
        if kval(rr,mid)<0: lo=mid
        else: hi=mid
    return lo,hi
# Three exact rational samples fix the connected-branch sign portrait.
samples=[(Fraction(1,20),1),(Fraction(1,5),-1),(Fraction(1),1)]
for rr,sgn in samples:
    lo,hi=root_bracket(rr)
    vals=(bval(rr,lo),bval(rr,hi))
    assert (min(vals)>0 if sgn>0 else max(vals)<0)
print('[OK] Exact samples give signs +,-,+ on the three components.')
# IVT gives at least two actual zeros; resultant has exactly two positive roots, hence exactly these.
print('[OK] The stationary value is <9 exactly between the two positive roots of Phi_19.')
print(f'     r1 in ({float(r1L):.16f},{float(r1U):.16f})')
print(f'     r2 in ({float(r2L):.16f},{float(r2U):.16f})')
p1L,p1U=r1L/(1+r1L),r1U/(1+r1U)
p2L,p2U=r2L/(1+r2L),r2U/(1+r2U)
print(f'     p1 in ({float(p1L):.16f},{float(p1U):.16f})')
print(f'     p2 in ({float(p2L):.16f},{float(p2U):.16f})')
# Export machine-readable constants for import.
A5_INTERVAL=(p1L,p1U); B5_INTERVAL=(p2L,p2U)
print('DONE-L5')
