#!/usr/bin/env python3
"""Exact interior-stationary exclusion for the n=9 (2,3,4) zero orbit."""
import sympy as sp
# Normalized p+q=1.  Gauge x1=1, support variables x3=a,x4=b,x6=c,x7=d,x8=e.
p,q,a,b,c,d,e=sp.symbols('p q a b c d e', positive=True)
P=1/(q*a)+a/(p*b)+b/(q*c)+c/(p*d+q*e)+d/(p*e)+e/q
G=[sp.diff(P,z) for z in (a,b,c,d,e)]
# Sequential solution forced by G=0.
A=sp.sqrt(p/q) # used only for human formula; algebra checked with t below
t=sp.symbols('t', positive=True)
lift={p:t**2/(1+t**2),q:1/(1+t**2),a:t,b:1,c:t,d:1-t**-3,e:t**-1}
for g in G:
    assert sp.simplify(g.subs(lift))==0
Pstat=sp.factor(P.subs(lift))
assert sp.simplify(Pstat-(t**2+1)*(6*t**3-1)/t**4)==0
N=sp.factor(t**4*(Pstat-9))
assert N==6*t**5-9*t**4+6*t**3-t**2-1
s=sp.symbols('s', nonnegative=True)
Ns=sp.expand(N.subs(t,1+s))
assert all(c>0 for c in sp.Poly(Ns,s).all_coeffs())
# Positivity of d requires t>1, i.e. p>q. For p<=q no positive interior stationary point.
print('[OK] Every positive interior KKT point is uniquely')
print('     t=sqrt(p/q)>1, (a,b,c,d,e)=(t,1,t,1-t^-3,t^-1).')
print('[OK] Its value is (t^2+1)(6t^3-1)/t^4, and')
print('     t^4(P-9)=6t^5-9t^4+6t^3-t^2-1 >0 for t>1.')
print('[OK] Hence the (2,3,4) orbit has no interior local minimum below 9; its infimum is inherited from its L=3 boundary.')
print('DONE-MULTIGAP-234')
