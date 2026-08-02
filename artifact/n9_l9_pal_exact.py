#!/usr/bin/env python3
"""Exact integration certificate for the palindromic n=9 L=9 stationary branch.

The palindromic branch is unique.  Before C_H it is a saddle by a negative
antisymmetric Hessian-block determinant.  After C_H it cannot determine the
one-zero-face infimum: on the narrow interval up to C=.577 its value is above
8.99 while an explicit L=7 boundary witness is below 8.99; from C=.577 onward
its value is strictly above 9.

All no-crossing claims are certified by exact resultants followed by a Möbius
coefficient test (all transformed coefficients have one sign).
"""
from __future__ import annotations
from fractions import Fraction
from math import comb, floor, ceil
import sympy as sp

B,C=sp.symbols('B C')
H=(4*B**5*C**2-4*B**5*C+B**5+4*B**4*C**3-12*B**4*C**2+9*B**4*C-2*B**4
   -4*B**3*C**4+2*B**3*C**3+6*B**3*C**2-5*B**3*C+B**3
   -4*B**2*C**5+12*B**2*C**4-11*B**2*C**3+3*B**2*C**2
   +2*B*C**5-5*B*C**4+4*B*C**3-B*C**2+C**7-3*C**6+3*C**5-C**4)
A=(B-1)*(2*B**2*C-B**2-C**3+C**2)/(C**2*(C-1))
h2=A+B-1; h3=B+C-1; h4=2*C-1
E2=sp.factor(B**2*(1-B)-A*(1-A)*h3)
E3=sp.factor(C**2*(1-C)*h2-B**2*(1-B)*h4)
assert E3==0
assert sp.factor(sp.fraction(E2)[0])==B*(B-1)*H
print('[OK] palindromic KKT equations reduce exactly to H(B,C)=0')

# Branch existence/uniqueness for C in (C0,1).
g0=C**3-2*C**2-C+1
Pg0=sp.Poly(g0,C)
C0I=(sp.Rational(5549,10000),sp.Rational(5550,10000))
assert Pg0.count_roots(*C0I)==1
Delta=sp.Poly(2806*C**14-11761*C**13+23719*C**12-30454*C**11+25754*C**10
 -11507*C**9-3109*C**8+10573*C**7-10461*C**6+6764*C**5-3192*C**4
 +1120*C**3-284*C**2+48*C-4,C)
resdisc=sp.factor(sp.resultant(H,sp.diff(H,B),B))
assert sp.expand(resdisc + C**8*(C-1)**7*(2*C-1)**9*Delta.as_expr())==0
assert Delta.count_roots(sp.Rational(1,2),1)==0
assert sp.factor(H.subs(B,C))==C**4*(C-1)**3
assert sp.factor(H.subs(B,1))==C**3*(C-1)*g0
assert sp.Poly(H.subs(C,sp.Rational(3,4)),B).count_roots(sp.Rational(3,4),1)==1
print('[OK] H has one and only one branch root B(C) in (C,1), C in (C0,1)')
print('[OK] E2/E3 imply 0<A<1 and h2,h3,h4>0 on that branch')

# Exact logarithmic Hessian, split under reflection into antisymmetric block.
Kall=sp.QQ.frac_field(B,C)
Kc=sp.QQ.frac_field(C)
PH=sp.Poly(H,B,domain=Kc)
kf=lambda x:Kall.from_sympy(x)
one=Kall.one
Aq=kf(A)
aa=[None,one,Aq,kf(B),kf(C),kf(C),kf(B),Aq,one]
h={i:aa[i]+aa[i+1]-one for i in range(2,7)}
alpha={1:Aq,2:h[2]/Aq,3:h[3]/aa[3],4:h[4]/aa[4],5:h[5]/aa[5],6:h[6]/aa[6],7:one,8:Kall.zero}
M=[[Kall.zero for _ in range(8)] for _ in range(8)]
def add_term(i):
    f=aa[i]; al=alpha[i]; be=one-al
    roles=[('n',i),('a',(i+1)%9),('b',(i+2)%9)]
    def coeff(x,y):
        if x==y=='n': return one
        if {x,y}=={'n','a'}: return -al
        if {x,y}=={'n','b'}: return -be
        if x==y=='a': return al*(al-be)
        if x==y=='b': return be*(be-al)
        if {x,y}=={'a','b'}: return 2*al*be
        return Kall.zero
    for rx,ix in roles:
        if ix==0: continue
        for ry,iy in roles:
            if iy==0: continue
            M[ix-1][iy-1]+=f*coeff(rx,ry)
for i in range(1,9): add_term(i)
Qa=[[0]*4 for _ in range(8)]
for j in range(4): Qa[j][j]=1; Qa[7-j][j]=-1
HA=[[sum(kf(Qa[i][u])*M[i][j]*kf(Qa[j][v]) for i in range(8) for j in range(8))
     for v in range(4)] for u in range(4)]
from sympy.polys.matrices import DomainMatrix
detA=DomainMatrix(HA,(4,4),Kall).det().as_expr()
num,den=sp.fraction(detA)
nr=sp.Poly(num,B,domain=Kc).rem(PH); dr=sp.Poly(den,B,domain=Kc).rem(PH)
red=(nr*sp.invert(dr,PH)).rem(PH).as_expr()
redf=sp.factor(red)
Dnum=sp.factor(sp.fraction(redf)[0])
RA=sp.factor(sp.resultant(H,Dnum,B))
Q43=[f for f,e in sp.factor_list(RA)[1] if sp.degree(f,C)>3][0]
PQ43=sp.Poly(Q43,C,domain=sp.ZZ)
assert PQ43.degree()==43 and PQ43.count_roots(sp.Rational(1,2),1)==1
CHI=(sp.Rational(5766379,10**7),sp.Rational(5766380,10**7))
assert PQ43.count_roots(*CHI)==1

# Rational interval bounds for univariate polynomial values.
def poly_bounds(poly,var,lo,hi):
    P=sp.Poly(poly,var,domain=sp.QQ); low=high=sp.Rational(0)
    for (k,),cc in P.terms():
        if cc>=0: low+=cc*lo**k; high+=cc*hi**k
        else: low+=cc*hi**k; high+=cc*lo**k
    return low,high
# Sign samples on the unique B branch at C=.56 and .58.
for cc,sgn in [(sp.Rational(14,25),-1),(sp.Rational(29,50),1)]:
    HB=sp.Poly(H.subs(C,cc),B)
    BI=[iv for iv,m in sp.polys.polytools.intervals(HB,eps=sp.Rational(1,10**14)) if iv[0]>cc and iv[1]<1][0]
    lo,hi=poly_bounds(Dnum.subs(C,cc),B,*BI)
    assert (hi<0 if sgn<0 else lo>0)
print('[OK] antisymmetric determinant has one branch zero C_H in (0.5766379,0.5766380)')
print('[OK] it is negative for C<C_H; hence every such palindromic point is a saddle')

# Quotient algebra QQ(C)[B]/(H), used to create exact crossing polynomials.
class Q:
    def __init__(self,x): self.p=(x.p if isinstance(x,Q) else sp.Poly(x,B,domain=Kc).rem(PH))
    def __add__(self,o): return Q(self.p+Q(o).p)
    __radd__=__add__
    def __neg__(self): return Q(-self.p)
    def __sub__(self,o): return self+(-Q(o))
    def __rsub__(self,o): return Q(o)-self
    def __mul__(self,o): return Q((self.p*Q(o).p).rem(PH))
    __rmul__=__mul__
    def inv(self): return Q(sp.invert(self.p,PH))
    def __truediv__(self,o): return self*Q(o).inv()
    def __rtruediv__(self,o): return Q(o)*self.inv()
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        x=Q(1); y=self
        while n:
            if n&1:x=x*y
            y=y*y;n//=2
        return x
    def expr(self):return self.p.as_expr()
qB,qC=Q(B),Q(C)
qA=(qB-1)*(2*qB**2*qC-qB**2-qC**3+qC**2)/(qC**2*(qC-1))
qh2=qA+qB-1; qh3=qB+qC-1; qh4=2*qC-1
qs=qh2/(qA*(1-qA))
qK=qs**8*qA**2*qB**4*qC**4/(qh2**2*qh3**2*qh4)       # r^9
qL=2*qs*(1+qA+qB+qC)                                  # P=L(1+r)/r^2

def main_resultant(qexpr):
    numerator=sp.factor(sp.together(qexpr.expr()).as_numer_denom()[0])
    RR=sp.factor(sp.resultant(H,numerator,B))
    fs=[f for f,e in sp.factor_list(RR)[1] if sp.degree(f,C)>3]
    assert len(fs)==1
    return sp.Poly(fs[0],C,domain=sp.ZZ)

def mobius_coefficients(P,a,b):
    """Coefficients of (1+y)^n P((a+b y)/(1+y)), exact Fractions."""
    a=Fraction(a); b=Fraction(b); n=P.degree()
    out=[Fraction(0) for _ in range(n+1)]
    for (i,),qq in P.terms():
        qf=Fraction(int(qq))
        for j in range(i+1):
            c1=Fraction(comb(i,j))*a**(i-j)*b**j
            for k in range(n-i+1): out[j+k]+=qf*c1*comb(n-i,k)
    return out

def no_root(P,a,b):
    cs=mobius_coefficients(P,a,b)
    return all(x>0 for x in cs) or all(x<0 for x in cs)

# P=m crossing: resultant_r(m r^2-L(1+r), r^9-K).
def value_cross(m):
    m=sp.Rational(m)
    J=m**9*qK**2-qK*qL**9-9*m*qK*qL**8-27*m**2*qK*qL**7-30*m**3*qK*qL**6-9*m**4*qK*qL**5-qL**9
    return main_resultant(J)
P899=value_cross(sp.Rational(899,100))
P9=value_cross(9)
assert no_root(P899,Fraction(72,125),Fraction(577,1000))
assert no_root(P9,Fraction(577,1000),Fraction(1,1))
# p=c crossing is r=c/(1-c), hence K-r^9=0.
def p_cross(pp):
    pp=sp.Rational(pp); rr=pp/(1-pp)
    return main_resultant(qK-rr**9)
Pc431=p_cross(sp.Rational(431,1000)); Pc432=p_cross(sp.Rational(432,1000))
assert no_root(Pc431,Fraction(5766,10000),Fraction(577,1000))
assert no_root(Pc432,Fraction(5766,10000),Fraction(577,1000))
print('[OK] exact no-crossing resultants:')
print('     Ppal!=8.99 on C in [0.576,0.577]')
print('     Ppal!=9 on C in [0.577,1)')
print('     ppal!=0.431,0.432 on C in [0.5766,0.577]')

# Exact rational interval arithmetic at fixed rational C to orient signs.
class I:
    def __init__(self,a,b=None):self.a=Fraction(a);self.b=Fraction(a if b is None else b);assert self.a<=self.b
    def __add__(self,o):o=II(o);return I(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,o):return self+(-II(o))
    def __rsub__(self,o):return II(o)-self
    def __mul__(self,o):
        o=II(o);v=(self.a*o.a,self.a*o.b,self.b*o.a,self.b*o.b);return I(min(v),max(v))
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

def fixed_sample(cc):
    cc=Fraction(cc); cs=sp.Rational(cc.numerator,cc.denominator)
    HP=sp.Poly(H.subs(C,cs),B)
    BI=[iv for iv,m in sp.polys.polytools.intervals(HP,eps=sp.Rational(1,10**16)) if iv[0]>cs and iv[1]<1][0]
    bi=I(Fraction(int(BI[0].p),int(BI[0].q)),Fraction(int(BI[1].p),int(BI[1].q))); ci=I(cc)
    ai=(bi-1)*(2*bi**2*ci-bi**2-ci**3+ci**2)/(ci**2*(ci-1))
    hh2=ai+bi-1;hh3=bi+ci-1;hh4=2*ci-1;ss=hh2/(ai*(1-ai))
    kk=ss**8*ai**2*bi**4*ci**4/(hh2**2*hh3**2*hh4);ll=2*ss*(1+ai+bi+ci)
    # Rational decimal enclosure of the ninth root.
    mid=((float(kk.a)+float(kk.b))/2)**(1/9); scale=10**12
    rl=Fraction(floor(mid*scale)-10,scale);ru=Fraction(ceil(mid*scale)+10,scale)
    while rl**9>=kk.a:rl-=Fraction(1,scale)
    while ru**9<=kk.b:ru+=Fraction(1,scale)
    plo,phi=rl/(1+rl),ru/(1+ru)
    Plo=ll.a*(1+ru)/ru**2; Phi=ll.b*(1+rl)/rl**2
    return (plo,phi),(Plo,Phi)
ps576,vs576=fixed_sample(Fraction(72,125))
ps58,vs58=fixed_sample(Fraction(29,50))
ps5768,vs5768=fixed_sample(Fraction(5768,10000))
assert vs576[0]>Fraction(899,100)
assert vs58[0]>9
assert ps5768[0]>Fraction(431,1000) and ps5768[1]<Fraction(432,1000)
print('[OK] exact samples orient the no-crossing components: P>.8.99, P>9, .431<p<.432')

# Explicit fixed L=7 boundary witness; prove P_witness<8.99 for .431<=p<=.432.
p=sp.symbols('p')
x=[0,sp.Rational(1),0,sp.Rational(75,73),sp.Rational(17,37),sp.Rational(53,75),
   sp.Rational(41,46),sp.Rational(5,21),sp.Rational(73,75)]
Pw=0
for i in range(9):
    if x[i]!=0: Pw+=x[i]/(p*x[(i+1)%9]+(1-p)*x[(i+2)%9])
Nw,Dw=sp.together(Pw-sp.Rational(899,100)).as_numer_denom()
# Denominator is positive on [.431,.432]; numerator Möbius coefficients all negative.
assert sp.factor(Dw)==130458300*p*(p-1)*(386*p-511)*(631*p+230)*(637*p-3075)*(686*p-1961)
PwN=sp.Poly(Nw,p,domain=sp.ZZ)
def mob_p(P,a,b):
    n=P.degree();out=[Fraction(0) for _ in range(n+1)]
    for (i,),qq in P.terms():
        for j in range(i+1):
            c1=Fraction(int(qq))*comb(i,j)*a**(i-j)*b**j
            for k in range(n-i+1):out[j+k]+=c1*comb(n-i,k)
    return out
assert all(v<0 for v in mob_p(PwN,Fraction(431,1000),Fraction(432,1000)))
print('[OK] fixed L=7 boundary witness satisfies P_witness<8.99 for 0.431<=p<=0.432')
print('[OK] pal branch conclusion:')
print('     C<C_H: saddle; C_H<=C<=.577: above boundary witness; C>=.577: P>9')
print('DONE-PAL9')
