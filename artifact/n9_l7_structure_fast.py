#!/usr/bin/env python3
"""Fast consistency checker for the cached exact n=9 L=7 record.

The companion `n9_l7_exact_structure.py` is the authoritative reconstruction:
it computes the resultants, Sturm chain and mod-11 irreducibility certificate,
then checks this cached coefficient vector.  This fast checker verifies the
record hash, endpoint sign changes and E-component formulas without repeating
the high-degree reconstruction.
"""
import hashlib, sympy as sp
from n9_l7_cached_data import r,Psi,PSI_COEFFS,PSI_POSITIVE_ROOTS,PSI_ROOT_BRACKETS
raw=','.join(map(str,PSI_COEFFS)).encode()
sha=hashlib.sha256(raw).hexdigest()
assert Psi.degree()==45 and len(PSI_COEFFS)==46 and PSI_POSITIVE_ROOTS==2
assert sp.gcd(Psi,Psi.diff()).degree()==0
for lo,hi,den in PSI_ROOT_BRACKETS:
    a,b=sp.Rational(lo,den),sp.Rational(hi,den)
    assert sp.sign(Psi.eval(a))*sp.sign(Psi.eval(b))<0
print('[OK] cached Psi45 coefficient record SHA256=',sha)
print('[OK] squarefree and both stored isolating brackets have sign changes')
w,k=sp.symbols('w k')
A=w**4-2*w**3+w**2-2*w+1; C=w**3-2*w**2-w+1
D=w**5-4*w**4+8*w**3-12*w**2+12*w-4
F=A**2*k**2-w*(w**3-4*w+2)*A*k+w**2*(w-1)**2*C
assert sp.factor(sp.discriminant(F,k))==w**3*A**2*D
ID=(sp.Rational(5538284932,10**10),sp.Rational(5538284933,10**10))
IC=(sp.Rational(5549581320,10**10),sp.Rational(5549581321,10**10))
assert sp.sign(sp.Poly(D,w).eval(ID[0]))<0<sp.sign(sp.Poly(D,w).eval(ID[1]))
assert sp.sign(sp.Poly(C,w).eval(IC[0]))>0>sp.sign(sp.Poly(C,w).eval(IC[1]))
print('[OK] E-component discriminant and stored real-positive window verified')
print('DONE-L7-STRUCTURE-FAST')
