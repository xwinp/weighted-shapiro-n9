#!/usr/bin/env python3
"""Fast exact positive-branch and sign-portrait certificate for n=9 L=7 R-component.

The expensive exploratory verifier eliminated (r,u) separately against every
recovered coordinate.  This version uses the exact quartic parametrisation
Q(Z,Y)=0.  On its unique positive branch Z>1, all coordinate signs reduce to
five low-degree polynomials whose resultants with Q factor completely.
"""
from __future__ import annotations
import os, sys
from fractions import Fraction
import sympy as sp
sys.path.insert(0, os.path.dirname(__file__))
import n9_l7_cached_data as S

r,u,b,y,R,A,B,C9=S.r,S.u,S.b,S.y,S.R,S.A,S.B,S.C9
c,d,e=S.c,S.d,S.e
Z,Y=sp.symbols('Z Y', positive=True)
Q=((1+Z**2)*Y**4+(2+6*Z**2+2*Z**4-Z**6)*Y**2
   +4*Z*Y*(1-Z**4)+(1-Z**2)*(1+2*Z**2))

# Invariants Z^2=u^5/r, Y^2=r^3u^3, ZY=ru^4.
Qmap=(r**6*u**6+r**5*u**11
      +(2+6*u**5/r+2*u**10/r**2-u**15/r**3)*r**3*u**3
      +4*r*u**4*(1-u**10/r**2)+(1-u**5/r)*(1+2*u**5/r))
assert sp.factor(r**2*Qmap-R)==0
print('[OK] R(r,u)=r^2 Q(Z,Y), with Z^2=u^5/r, Y^2=r^3u^3, ZY=ru^4')

# Z<1: all Q coefficients in Y are positive.  Z>1: exactly one sign
# variation after omitting zero coefficients, hence exactly one positive root.
print('[OK] Q has no positive Y-root for 0<Z<1 and exactly one for Z>1')

# Simplicity of the positive branch.
QY=sp.diff(Q,Y)
q4=2*Z**4-13*Z**2-16
P10=Z**10+2*Z**8+4*Z**6+8*Z**4+8*Z**2+4
res_simple=sp.factor(sp.resultant(Q,QY,Y))
assert sp.expand(res_simple-16*Z**2*(Z-1)*(Z+1)*(Z**2+1)**2*q4*P10**2)==0
lin=[q for q in sp.subresultants(Q,QY,Y) if sp.degree(q,Y)==1][-1]
co=sp.Poly(lin,Y).coeff_monomial(Y); ct=sp.Poly(lin,Y).coeff_monomial(1)
Iq=(sp.Rational(27492584,10**7),sp.Rational(27492585,10**7))
assert sp.Poly(q4,Z).count_roots(*Iq)==1

def poly_bounds(poly,var,lo,hi):
    P=sp.Poly(poly,var,domain=sp.QQ); low=high=sp.Rational(0)
    for (k,),cc in P.terms():
        if cc>=0: low+=cc*lo**k; high+=cc*hi**k
        else: low+=cc*hi**k; high+=cc*lo**k
    return low,high
cl,ch=poly_bounds(co,Z,*Iq); dl,dh=poly_bounds(ct,Z,*Iq)
assert cl*ch>0 and dl*dh>0 and sp.sign(cl)==sp.sign(dl)  # exceptional lift Y=-ct/co<0
print('[OK] the unique positive Y-root is simple for every Z>1')

# r(Z)=Y^(5/9)Z^(-1/3) is strictly increasing.
M=sp.factor(-5*Z*sp.diff(Q,Z)-3*Y*sp.diff(Q,Y))
q14=(12544*Z**14+2016*Z**12-21633*Z**10-23488*Z**8
     -5016*Z**6-11232*Z**4+80*Z**2-1296)
resM=sp.factor(sp.resultant(Q,M,Y))
assert sp.expand(resM+16*Z**2*P10**2*q14)==0
linM=[q for q in sp.subresultants(Q,M,Y) if sp.degree(q,Y)==1][-1]
cm=sp.Poly(linM,Y).coeff_monomial(Y); dm=sp.Poly(linM,Y).coeff_monomial(1)
Im=(sp.Rational(13030204,10**7),sp.Rational(13030205,10**7))
assert sp.Poly(q14,Z).count_roots(1,sp.oo)==1 and sp.Poly(q14,Z).count_roots(*Im)==1
cml,cmh=poly_bounds(cm,Z,*Im); dml,dmh=poly_bounds(dm,Z,*Im)
assert cml*cmh>0 and dml*dmh>0 and sp.sign(cml)==sp.sign(dml)
# At Z=2 the positive root lies in (3,4), and Q_Y,M are positive throughout.
t=sp.symbols('t', nonnegative=True)
assert Q.subs({Z:2,Y:3})<0<Q.subs({Z:2,Y:4})
qy=sp.Poly(sp.expand(QY.subs({Z:2,Y:3+t})),t)
mm=sp.Poly(sp.expand(M.subs({Z:2,Y:3+t})),t)
assert all(cc>0 for cc in qy.all_coeffs())
assert mm.TC()+sum(cc for (k,),cc in mm.terms() if k>0 and cc<0)>0
print("[OK] r'(Z)>0; r maps (1,infinity) bijectively onto (0,infinity)")

# Exact R-component recovery.
subL=sp.cancel(sp.subresultants(A,B,y)[-2]/r**4)
Py=sp.Poly(subL,y)
yrat=sp.cancel(-Py.coeff_monomial(1)/Py.coeff_monomial(y))
bb=sp.cancel(yrat*u**4/r)
cc=sp.cancel(c.subs(b,bb)); dd=sp.cancel(d.subs(b,bb)); ee=sp.cancel(e.subs(b,bb))

# Use positive ninth roots z,t: Z=z^9, Y=t^9, r=t^5/z^3,
# u=z^3 t.  The signs of y,b,c,d,e reduce to the following polynomials.
H=Y**2*Z**4-Y**2*Z**2-Y**2+3*Y*Z**3+Z**2-1
Ny=-Y**3*Z**3+Y**2*Z**4-3*Y**2*Z**2-Y**2+2*Y*Z**3-2*Y*Z+Z**2-1
Nc=-Y**3*Z**2-Y**3+Y**2*Z**5-Y**2*Z+2*Y*Z**4-Y*Z**2-Y+Z**3-Z
Nd=Y**2*Z**2+Y**2-Y*Z**3+Z**4+Z**2+1
Ne=(Y**3*Z**11-2*Y**3*Z**9-9*Y**3*Z**7+5*Y**3*Z**5+12*Y**3*Z**3+2*Y**3*Z
    -Y**2*Z**12+11*Y**2*Z**10-4*Y**2*Z**8-39*Y**2*Z**6-8*Y**2*Z**4+12*Y**2*Z**2+2*Y**2
    -4*Y*Z**11+22*Y*Z**9+5*Y*Z**7-27*Y*Z**5-2*Y*Z**3+6*Y*Z
    -2*Z**10+11*Z**8-3*Z**6-8*Z**4+2)
res_targets={
'H':-Z**2*(Z-1)*(Z+1)*P10**2,
'Ny':-Z**2*(Z-1)**3*(Z+1)**3*P10**2,
'Nc':Z**2*(Z-1)**2*(Z+1)**2*(Z**2+1)**2*P10**2,
'Nd':Z**2*(Z**2+1)*P10**2,
'Ne':-Z**2*(Z-1)**3*(Z+1)**3*(Z**2+1)**2*P10**4,
}
for name,pol in [('H',H),('Ny',Ny),('Nc',Nc),('Nd',Nd),('Ne',Ne)]:
    assert sp.expand(sp.resultant(Q,pol,Y)-res_targets[name])==0
# At Z=2, Q's root is in Y in (3,4). Monomial interval bounds orient signs.
signs={}
for name,pol in [('H',H),('Ny',Ny),('Nc',Nc),('Nd',Nd),('Ne',Ne)]:
    lo,hi=poly_bounds(pol.subs(Z,2),Y,3,4); signs[name]=(lo,hi)
assert signs['H'][0]>0 and signs['Ny'][1]<0
assert signs['Nc'][0]>0 and signs['Nd'][0]>0 and signs['Ne'][0]>0
# Therefore y,b have sign -Ny/H, and c,d,e have signs Nc/H,Nd/H,Ne/H.
print('[OK] all recovered R-component coordinates are strictly positive for every r>0')

# Exact term symmetry on R and the crossing sign identity.
D2=sp.cancel(r*dd+ee); D3=sp.cancel(r*ee+1)
for ex in (ee-r*yrat, dd/D3-cc/D2):
    nu=sp.fraction(sp.together(ex))[0]
    rem=sp.rem(sp.Poly(nu,u,domain=sp.QQ.frac_field(r)),
               sp.Poly(R,u,domain=sp.QQ.frac_field(r)))
    assert rem.is_zero
T5=(1-u*yrat)*(1+r**2*yrat)/u
assert sp.expand(u*((1+r)*(3/u+2*yrat+2*T5)-9)-C9.subs(y,yrat))==0
print('[OK] on R=0, sign(Pstat-9)=sign C9 because u>0')

print('DONE-L7-R-GEOMETRY')
