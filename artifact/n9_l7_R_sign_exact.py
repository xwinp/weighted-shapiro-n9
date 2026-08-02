#!/usr/bin/env python3
"""Exact sign portrait on the unique positive n=9 L=7 R branch."""
from __future__ import annotations
import os,sys
from fractions import Fraction
import sympy as sp
sys.path.insert(0,os.path.dirname(__file__))
import n9_l7_cached_data as S
r,u,b,y,R,A,B,C9=S.r,S.u,S.b,S.y,S.R,S.A,S.B,S.C9
c,d,e=S.c,S.d,S.e
subL=sp.cancel(sp.subresultants(A,B,y)[-2]/r**4)
Py=sp.Poly(subL,y); yrat=sp.cancel(-Py.coeff_monomial(1)/Py.coeff_monomial(y))
bb=sp.cancel(yrat*u**4/r);cc=sp.cancel(c.subs(b,bb));dd=sp.cancel(d.subs(b,bb));ee=sp.cancel(e.subs(b,bb))
D2=sp.cancel(r*dd+ee);D3=sp.cancel(r*ee+1)
for ex in (ee-r*yrat,dd/D3-cc/D2):
    nu=sp.fraction(sp.together(ex))[0]
    rem=sp.rem(sp.Poly(nu,u,domain=sp.QQ.frac_field(r)),sp.Poly(R,u,domain=sp.QQ.frac_field(r)))
    assert rem.is_zero
T5=(1-u*yrat)*(1+r**2*yrat)/u
assert sp.expand(u*((1+r)*(3/u+2*yrat+2*T5)-9)-C9.subs(y,yrat))==0
print('[OK] term symmetry and u(Pstat-9)=C9 are exact on R=0')

class I:
    def __init__(self,a,b=None):self.a=Fraction(a);self.b=Fraction(a if b is None else b)
    def __add__(self,o):o=II(o);return I(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,o):return self+(-II(o))
    def __rsub__(self,o):return II(o)-self
    def __mul__(self,o):o=II(o);v=(self.a*o.a,self.a*o.b,self.b*o.a,self.b*o.b);return I(min(v),max(v))
    __rmul__=__mul__
    def inv(self):assert not self.a<=0<=self.b;return I(1/self.b,1/self.a)
    def __truediv__(self,o):return self*II(o).inv()
    def __rtruediv__(self,o):return II(o)/self
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        if n==0:return I(1)
        if n%2==0 and self.a<0<self.b:return I(0,max(self.a**n,self.b**n))
        v=(self.a**n,self.b**n);return I(min(v),max(v))
def II(x):return x if isinstance(x,I) else I(x)
def ev(ex,rv,ui):
    if ex.is_Number:return I(Fraction(int(ex.p),int(ex.q)))
    if ex==r:return I(rv)
    if ex==u:return ui
    if ex.is_Add:
        z=I(0)
        for a in ex.args:z=z+ev(a,rv,ui)
        return z
    if ex.is_Mul:
        z=I(1)
        for a in ex.args:z=z*ev(a,rv,ui)
        return z
    if ex.is_Pow:return ev(ex.base,rv,ui)**int(ex.exp)
    raise TypeError(ex)
BRACKETS={
 Fraction(1,20):(Fraction(13439778404,24467678985),Fraction(11935152089,21728443816)),
 Fraction(1,5):(Fraction(10594873453,14594752717),Fraction(6304584465,8684752268)),
 Fraction(1,1):(Fraction(41416694783,35787683323),Fraction(42608041979,36817112552)),
}
def sample(rv):
    lo,hi=BRACKETS[rv]; rr=sp.Rational(rv.numerator,rv.denominator)
    RP=sp.Poly(R.subs(r,rr),u)
    assert sp.sign(RP.eval(sp.Rational(lo.numerator,lo.denominator)))*sp.sign(RP.eval(sp.Rational(hi.numerator,hi.denominator)))<0
    ui=I(lo,hi); yi=ev(yrat,rv,ui); ri=I(rv)
    return (-2*ri**3*ui*yi**2+2*ri**3*yi-2*ri**2*ui*yi**2+2*ri**2*yi+5*ri-9*ui+5)
V1,V2,V3=sample(Fraction(1,20)),sample(Fraction(1,5)),sample(Fraction(1,1))
assert V1.a>0 and V2.b<0 and V3.a>0
assert S.PSI_POSITIVE_ROOTS==2
print('[OK] exact samples give Pstat-9 signs +,-,+')
print('[OK] the unique R branch is below 9 exactly between the two Psi_45 roots')
print('DONE-L7-R-SIGN')
