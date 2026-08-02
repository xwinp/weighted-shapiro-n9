#!/usr/bin/env python3
import sympy as sp
D=sp.symbols('D')
U=sp.Poly(D**7-5*D**6+7*D**5+D**4-9*D**3+5*D**2+2*D-1,D,domain=sp.ZZ)
P=sp.Poly(D**53 - 35*D**52 + 576*D**51 - 5900*D**50 + 41897*D**49 - 216833*D**48 + 832382*D**47 - 2336265*D**46 + 4429793*D**45 - 3784357*D**44 - 7223658*D**43 + 33147037*D**42 - 55521131*D**41 + 22859182*D**40 + 101237436*D**39 - 235704924*D**38 + 169107241*D**37 + 205476455*D**36 - 585656618*D**35 + 415758909*D**34 + 376238795*D**33 - 971764902*D**32 + 510760892*D**31 + 626023743*D**30 - 1061506109*D**29 + 238380185*D**28 + 746136670*D**27 - 673728820*D**26 - 139576083*D**25 + 514843736*D**24 - 157558202*D**23 - 215220573*D**22 + 152882216*D**21 + 53378492*D**20 - 75992808*D**19 - 7598875*D**18 + 28647847*D**17 + 484528*D**16 - 9505197*D**15 - 43708*D**14 + 2799071*D**13 + 112449*D**12 - 693213*D**11 - 87959*D**10 + 134941*D**9 + 36021*D**8 - 17519*D**7 - 8701*D**6 + 642*D**5 + 1126*D**4 + 189*D**3 - 42*D**2 - 19*D - 2,D,domain=sp.ZZ)
Q2=sp.Poly(D**2-D-1,D);Q5=sp.Poly(D**5-3*D**4+D**3+3*D**2-2*D-1,D);Q12=sp.Poly(D**12-8*D**11+23*D**10-22*D**9-21*D**8+58*D**7-21*D**6-36*D**5+25*D**4+10*D**3-6*D**2-4*D-1,D)
print('[U] roots (0,1/2)=',U.count_roots(0,sp.Rational(1,2)))
assert U.count_roots(0,sp.Rational(1,2))==1
I=(sp.Rational(3610644899142,10**13),sp.Rational(3610644899144,10**13))
assert U.count_roots(*I)==1
print('[U] D_inf bracket',float(I[0]),float(I[1]),'signs',sp.sign(U.eval(I[0])),sp.sign(U.eval(I[1])))
R=sp.rem(P,U)
print('[P mod U]=',R.as_expr())
# Rational interval Horner
from fractions import Fraction
def mul(A,B):
 v=[A[0]*B[0],A[0]*B[1],A[1]*B[0],A[1]*B[1]];return min(v),max(v)
def add(A,B):return A[0]+B[0],A[1]+B[1]
def peval(poly,I):
 out=(Fraction(0),Fraction(0))
 for c in poly.all_coeffs():out=add(mul(out,I),(Fraction(int(c)),Fraction(int(c))))
 return out
IF=(Fraction(int(I[0].p),int(I[0].q)),Fraction(int(I[1].p),int(I[1].q)))
rI=peval(R,IF);print('[R interval]',float(rI[0]),float(rI[1]));assert rI[0]>0
for Q in (Q2,Q5,Q12):
 qi=peval(Q,IF);print('[den factor]',Q.degree(),float(qi[0]),float(qi[1]));assert not(qi[0]<=0<=qi[1])
# (D-2)<0 and P=R>0 at root => theta limit <0
print('[CERT] Theta_infty < 0 at unique D_inf root')
print('DONE-N9-TAIL-ENDPOINT')
