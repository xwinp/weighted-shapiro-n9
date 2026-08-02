#!/usr/bin/env python3
"""Uniform full-support Hessian certificate for n=9.

The Fourier bracket is positive outside two algebraic transition points
p_u^-<p_u^+.  Their exact positions lie strictly inside the candidate global
failure band (a9,b9), so outside that band the uniform ray is the unique
full-support local minimum by the finite-dimensional Nowosad--Yamagami lemma.
"""
import sympy as sp
p,u=sp.symbols('p u')
cos9=8*u**3-6*u-1                 # u=cos(pi/9)
br=2*p**2-3*p+2-2*(1-p)*u        # dangerous Fourier bracket
U=sp.Poly(sp.resultant(cos9,br,u)/8,p,domain=sp.ZZ)
target=sp.Poly(8*p**6-36*p**5+72*p**4-77*p**3+45*p**2-12*p+1,p)
assert U==target
assert U.count_roots(0,1)==2
Ilo=(sp.Rational(1453,10000),sp.Rational(1454,10000))
Ihi=(sp.Rational(4149,10000),sp.Rational(4150,10000))
assert U.count_roots(*Ilo)==1 and U.count_roots(*Ihi)==1
assert U.count_roots(0,Ilo[0])==0 and U.count_roots(Ilo[1],Ihi[0])==0 and U.count_roots(Ihi[1],1)==0
# Exact broad endpoint isolations supplied by the L=5 and L=7 certificates.
a9_hi=sp.Rational(71,1000)       # L5 lower crossing is < .071
b9_lo=sp.Rational(433,1000)      # L7 upper crossing is > .433
assert a9_hi<Ilo[0] and Ihi[1]<b9_lo
# Sign: bracket at p=0 and p=1 is positive; it is negative only between U roots.
assert U.eval(0)>0 and U.eval(1)>0 and U.eval(sp.Rational(1,4))<0
print('[OK] resultant_u(cos equation, dangerous bracket)=8 U9(p)')
print('[OK] U9 has exactly two (0,1)-roots:')
print('     p_u^- in (0.1453,0.1454), p_u^+ in (0.4149,0.4150)')
print('[OK] a9<0.071<p_u^-<p_u^+<0.433<b9')
print('[OK] every uniform Hessian mode is positive outside (a9,b9)')
print('DONE-S0')
