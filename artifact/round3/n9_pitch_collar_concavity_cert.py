#!/usr/bin/env python3
"""Exact pitchfork-collar concavity certificate for the n=9 L=9 non-palindromic arc.

On A in [0.1793,0.1798], write A=A0+d and
 sigma=s0+s1*d+s2*d^2+u.  The core equation N=0 has a unique root and
N(d,-U)>0>N(d,+U), so |u(d)|<U.  All interval bounds below are exact QQ
absolute-sum bounds on centered polynomials.  They prove that the common
Hessian numerator T(A,sigma(A)) is strictly concave throughout the collar.
Combined with the exact reflection-fixed pitchfork point (T=T'=0), this gives
T<0 away from the palindromic point, hence Theta<0 on both non-palindromic
sides of the collar (the original common denominator is positive on the
strict admissible KKT domain).
"""
from __future__ import annotations
from fractions import Fraction as F
from pathlib import Path
import json, gzip, importlib.util

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('qm',HERE/'n9_q_mean_envelope_full_cert.py')
qm=importlib.util.module_from_spec(spec);spec.loader.exec_module(qm)

A0=F(3591,20000)       # 0.17955
H=F(1,4000)            # collar [0.1793,0.1798]
U=F(1,10**12)
PRED=(F(6175471202859,10**13),F(2979818418003,5*10**17),F(3049060863693,5*10**12))

# exact centered core polynomial
NP=qm.compose(qm.MATS['N'],A0,PRED)
def _as_fraction_field(c):
    # SymPy Rational exposes p/q when python-flint is active and
    # numerator/denominator otherwise.  Convert through Python ints so
    # both backends construct the same QQ element.
    if hasattr(c, 'p') and hasattr(c, 'q'):
        return F(int(c.p), int(c.q))
    return F(int(c.numerator), int(c.denominator))

NTERMS=[(ij[0],ij[1],_as_fraction_field(c)) for ij,c in NP.items()]

# exact centered common Hessian numerator (precomputed from the exact rational
# W23,W24,W34 expressions; the JSON records every QQ coefficient)
raw=(HERE/'n9_pitch_theta_tube_terms.json')
if raw.exists(): data=json.loads(raw.read_text())
else:
    with gzip.open(HERE/'n9_pitch_theta_tube_terms.json.gz','rt') as f: data=json.load(f)
assert data['a0']==[A0.numerator,A0.denominator]
assert data['h']==[H.numerator,H.denominator]
assert tuple(F(a,b) for a,b in data['pred'])==PRED
TTERMS=[(int(i),int(j),F(c)) for i,j,c in data['terms']]

def fall(n,k):
 r=1
 for t in range(k):r*=n-t
 return r

def dbound(terms,di,dj):
 c=F(0);r=F(0)
 for i,j,a in terms:
  if i<di or j<dj:continue
  z=a*fall(i,di)*fall(j,dj); ii=i-di;jj=j-dj
  if ii==0 and jj==0:c+=z
  else:r+=abs(z)*H**ii*U**jj
 return (c-r,c+r)

def add(x,y):return (x[0]+y[0],x[1]+y[1])
def neg(x):return (-x[1],-x[0])
def mul(x,y):
 v=(x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]);return(min(v),max(v))
def div(x,y):
 assert not(y[0]<=0<=y[1])
 v=(x[0]/y[0],x[0]/y[1],x[1]/y[0],x[1]/y[1]);return(min(v),max(v))
def sq(x):return mul(x,x)
def fl(x):return float(x)

# root tube
Nm=qm.slice_bound(NP,H,-U);Np=qm.slice_bound(NP,H,U)
assert Nm[0]>0 and Np[1]<0

Nd=dbound(NTERMS,1,0);Nu=dbound(NTERMS,0,1)
Ndd=dbound(NTERMS,2,0);Ndu=dbound(NTERMS,1,1);Nuu=dbound(NTERMS,0,2)
assert Nu[1]<0
up=div(neg(Nd),Nu)
upp=div(neg(add(add(Ndd,mul((F(2),F(2)),mul(Ndu,up))),mul(Nuu,sq(up)))),Nu)

Td=dbound(TTERMS,1,0);Tu=dbound(TTERMS,0,1)
Tdd=dbound(TTERMS,2,0);Tdu=dbound(TTERMS,1,1);Tuu=dbound(TTERMS,0,2)
tpp=add(add(add(Tdd,mul((F(2),F(2)),mul(Tdu,up))),mul(Tuu,sq(up))),mul(Tu,upp))

print('[OK] collar A=[0.1793,0.1798], core tube |u| <= 1e-12')
print('[OK] N(d,-U) lower =',fl(Nm[0]),'; N(d,+U) upper =',fl(Np[1]))
print('[OK] N_u interval =',tuple(map(fl,Nu)))
print('[OK] u\' interval =',tuple(map(fl,up)))
print('[OK] u\'\' interval =',tuple(map(fl,upp)))
print('[OK] d^2/dd^2 T(A,sigma(A)) interval =',tuple(map(fl,tpp)))
assert tpp[1] < 0
print('[CERT] T along the unique core root is strictly concave on the full pitchfork collar.')
print('DONE-N9-PITCH-COLLAR-CONCAVITY')
