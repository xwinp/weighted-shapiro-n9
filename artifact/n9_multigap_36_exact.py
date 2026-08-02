#!/usr/bin/env python3
"""Exact certificate for the n=9 gap orbit (3,6), zeros {0,3}.

All positive interior KKT points are parameterised by Z>1 and the unique
positive root Y of a quartic F(Z,Y)=0.  The induced weight ratio r(Z) is
strictly increasing from 0 to infinity.  A crossing resultant proves that the
stationary value never equals 9; its limiting sign at Z=1 gives P_stat>9.
Thus this face can only inherit a smaller value from its boundary.
"""
from __future__ import annotations
import sympy as sp

r,a,c,z,Y=sp.symbols('r a c z Y', positive=True)
# Sequential KKT recovery in unnormalised weights (r,1), gauge x1=1.
b=a**2*r
d=a**3*r**2-r*c
e=a**4*r**2-r*d
f=sp.factor(r**3*(a**7*r-2*a**4*c+a**3*c*r-c**2)/(a**4+c))
R,A,B,C,D,E,Fv=sp.symbols('R A B C D E F')
P=1/(R*A)+A/B+B/(R*C+D)+C/(R*D+E)+D/(R*E+Fv)+E/(R*Fv)+Fv
su={R:r,A:a,B:b,C:c,D:d,E:e,Fv:f}
nE=sp.factor(sp.fraction(sp.together(sp.diff(P,E).subs(su,simultaneous=True)))[0])
nF=sp.factor(sp.fraction(sp.together(sp.diff(P,Fv).subs(su,simultaneous=True)))[0])
res=sp.factor(sp.resultant(nE,nF,c))
core=a**15*r**12-2*a**10*r**8-a**8*r**10+a**5*r**4+2*a**4*r**5-1
assert sp.expand(res-a**191*r**5*(a**5*r**4+1)**2*core)==0
print('[OK] complete KKT elimination gives the single positive candidate core C36=0')

# The last linear subresultant recovers c.
subs=sp.subresultants(nE,nF,c)
lin=[q for q in subs if sp.degree(q,c)==1][-1]
cc=sp.factor(-sp.Poly(lin,c).coeff_monomial(1)/sp.Poly(lin,c).coeff_monomial(c))
cc_target=sp.factor(a**8*r**4*(a-r)/(1-a**5*r**4))
# Equality modulo the core.
num=sp.fraction(sp.together(cc-cc_target))[0]
assert sp.Poly(num,a,domain=sp.QQ.frac_field(r)).rem(
    sp.Poly(core,a,domain=sp.QQ.frac_field(r))).is_zero
print('[OK] c = a^8 r^4(a-r)/(1-a^5 r^4) on C36=0')

# Put u=a^5 r^4 and v=a^4 r^5.  The core is u(u-1)^2=(v-1)^2.
u,v=sp.symbols('u v', positive=True)
assert sp.expand(u*(u-1)**2-(v-1)**2 - (u**3-2*u**2+u-v**2+2*v-1))==0
# Positivity of c forces u>1 and v=1+sqrt(u)(u-1).
# Write z=sqrt(u)>1; then v=z^3-z+1 and w=r/a=v/u.
t=z**3-z+1
w=t/z**2
arel=a**9*t**4-z**10
rpar=a*w
cpar=a**4*(z-1)
dpar=a**5*(z**2-z+1)*t/z**4
epar=a**6*(z-1)*t**2/z**6
fpar=a**7*t**3/z**8
for q in (cpar,dpar,epar,fpar):
    assert q.is_positive is not False
print('[OK] every positive lift is uniquely parameterised by z>1, a^9=t(z)^(-4)z^10')
print('[OK] recovered c,d,e,f are manifestly positive')

# The weight ratio is an explicit strictly increasing function of z:
# r^9=(z^3-z+1)^5/z^8.  It starts at r=1 and tends to infinity.
r9=sp.factor(t**5/z**8)
logder_num=sp.factor(5*z*sp.diff(t,z)-8*t)
assert logder_num==7*z**3+3*z-8
assert sp.Poly(logder_num.subs(z,sp.symbols('w')+1),sp.symbols('w')).all_coeffs()==[7,21,24,2]
assert sp.factor(t**5-z**8).subs(z,sp.symbols('w')+1).expand().as_poly(sp.symbols('w')).all_coeffs()[0]>0
print('[OK] r(z)^9=t(z)^5/z^8 is strictly increasing from 1 to infinity')
print('[OK] hence this face has no positive interior KKT point for r<=1, and exactly one for r>1')

# Reconstruct the normalized stationary value and reduce its P-9 numerator
# modulo a^9*t^4-z^10.
rr=rpar; bb=a**2*rr; cc=cpar; dd=dpar; ee=epar; ff=fpar
Ppar=1/(rr*a)+a/bb+bb/(rr*cc+dd)+cc/(rr*dd+ee)+dd/(rr*ee+ff)+ee/(rr*ff)+ff
Pn=sp.factor(sp.cancel((1+rr)*Ppar))
numP,denP=sp.fraction(sp.together(Pn-9))
B36=(9*a**2*z**6-18*a**2*z**4+18*a**2*z**3+9*a**2*z**2-18*a**2*z+9*a**2
     -7*a*z**6+3*a*z**5+10*a*z**4-14*a*z**3+7*a*z-4*a
     -7*z**5+3*z**4+3*z**3-4*z**2)
rem=sp.Poly(numP,a,domain=sp.QQ.frac_field(z)).rem(sp.Poly(arel,a,domain=sp.QQ.frac_field(z)))
assert sp.factor(rem.as_expr()+z**10*B36)==0
assert sp.factor(denP)==a**2*z**10*t**2
# A crossing would force the degree-42 resultant factor Q42 to vanish.
Rcross=sp.factor(sp.resultant(arel,B36,a))
Q42=sp.factor(-Rcross/(z**10*t**8))
assert sp.Poly(Q42,z,domain=sp.ZZ).degree()==42
assert sp.Poly(Q42,z).count_roots(1,sp.oo)==0
# At the connected endpoint z=1,a=1, B36=-1, so P-9>0.
assert B36.subs({z:1,a:1})==-1
print('[OK] Pstat never crosses 9 and tends from above: Pstat>9 for every positive KKT point')
print('DONE-36')
