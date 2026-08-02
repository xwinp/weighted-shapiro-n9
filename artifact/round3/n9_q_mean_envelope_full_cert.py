#!/usr/bin/env python3
"""Exact centered mean-envelope certificate for the n=9 non-palindromic branch.

For each rational A interval, write
    sigma = s0 + s1*d + s2*d^2 + u,   d=A-A0.
The script proves with exact QQ arithmetic that the unique root of the
non-palindromic core N(A,sigma)=0 lies in |u|<U and that on the whole tube
    QN_modcore < 0 < QD_modcore.
On N=0 this implies Q_{321/1250}<0.

The pitchfork collar [0.17930,0.17980] is handled by the dedicated concavity certificate.  This script covers the upper collar through A=0.361065>D_infty as well.

High-precision numerics only choose a predictor. Every accepted sign is
recomputed exactly, so a poor predictor can only make the script subdivide.
"""
from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import argparse, json, math, time
import mpmath as mp
from sympy.polys.domains import QQ
from sympy.polys.rings import ring

HERE=Path(__file__).resolve().parent
DATA=json.loads((HERE/'n9_core_qdir_coeffs.json').read_text())
R,d,u=ring('d,u',QQ)
mp.mp.dps=70


def build(name):
    x=DATA[name]; ma=x['degA']; ms=x['degS']
    rows=[[0]*(ma+1) for _ in range(ms+1)]
    terms=[]
    for i,j,c in x['terms']:
        rows[j][i]=int(c); terms.append((i,j,int(c)))
    return rows,ma,ms,terms

MATS={k:build(k) for k in ('N','QN','QD')}
assert (MATS['N'][1],MATS['N'][2],len(MATS['N'][3]))==(56,52,1107)


def ev(terms,a,s,da=0,ds=0):
    z=mp.mpf('0')
    for i,j,c in terms:
        if i<da or j<ds: continue
        f=1
        for k in range(da): f*=i-k
        for k in range(ds): f*=j-k
        z += c*f*a**(i-da)*s**(j-ds)
    return z


def predictor(a):
    T=MATS['N'][3]
    root=mp.findroot(lambda x:ev(T,a,x),(.60,.66),tol=mp.mpf('1e-50'),maxsteps=80)
    na,ns=ev(T,a,root,1,0),ev(T,a,root,0,1)
    p=-na/ns
    pp=-(ev(T,a,root,2,0)+2*ev(T,a,root,1,1)*p+ev(T,a,root,0,2)*p*p)/ns
    return root,p,pp/2


def qr(x): return QQ(x.numerator,x.denominator)
def fr(x,digits=13): return Fraction(str(mp.nstr(x,digits)))


def shift_row(row,a0,ma):
    ap=[Fraction(1)]*(ma+1)
    for i in range(1,ma+1): ap[i]=ap[i-1]*a0
    out=R.zero
    for i,c in enumerate(row):
        if not c: continue
        for k in range(i+1): out += c*math.comb(i,k)*qr(ap[i-k])*d**k
    return out


def compose(mat,a0,pred):
    rows,ma,ms,_=mat
    shifted=[shift_row(row,a0,ma) for row in rows]
    pp=qr(pred[0])+qr(pred[1])*d+qr(pred[2])*d*d+u
    out=R.zero
    for j in range(ms,-1,-1): out=out*pp+shifted[j]
    return out


def powers(x,n):
    out=[QQ.one]*(n+1)
    for i in range(1,n+1):out[i]=out[i-1]*x
    return out


def bound(P,h,U):
    hp=powers(qr(h),P.degree(d));up=powers(qr(U),P.degree(u))
    c=QQ.zero;r=QQ.zero
    for (i,j),v in P.items():
        if i==0 and j==0:c+=v
        else:r+=abs(v)*hp[i]*up[j]
    return c-r,c+r


def slice_bound(P,h,uv):
    uv=qr(uv);co={}
    for (i,j),v in P.items():co[i]=co.get(i,QQ.zero)+v*uv**j
    c=co.get(0,QQ.zero);r=QQ.zero;pw=QQ.one;hh=qr(h)
    for i in range(1,max(co)+1):
        pw*=hh;r+=abs(co.get(i,QQ.zero))*pw
    return c-r,c+r


def dec(x): return float(mp.mpf(int(x.numerator))/mp.mpf(int(x.denominator)))


def certify(lo,hi,depth=0):
    a0=(lo+hi)/2;h=(hi-lo)/2
    av=mp.mpf(a0.numerator)/a0.denominator
    pred=tuple(fr(x) for x in predictor(av))
    t=time.time()
    polys={k:compose(MATS[k],a0,pred) for k in ('N','QN','QD')}
    chosen=None
    for e in range(13,2,-1):
        U=Fraction(1,10**e)
        nm=slice_bound(polys['N'],h,-U);np=slice_bound(polys['N'],h,U)
        if nm[0]>0 and np[1]<0:
            chosen=(U,nm,np);break
    if chosen:
        U,nm,np=chosen;qn=bound(polys['QN'],h,U);qd=bound(polys['QD'],h,U)
        ok=qn[1]<0 and qd[0]>0
    else:ok=False
    if not ok:
        if depth>=7 or hi-lo<=Fraction(1,10**5):
            raise AssertionError(f'uncertified [{lo},{hi}]')
        m=(lo+hi)/2
        return certify(lo,m,depth+1)+certify(m,hi,depth+1)
    print(f'[OK] [{dec(lo):.10f},{dec(hi):.10f}] U={dec(U):.1e} '
          f'QN_hi={dec(qn[1]):.5e} QD_lo={dec(qd[0]):.5e} {time.time()-t:.2f}s')
    return [(lo,hi,pred,U,nm,np,qn,qd)]

# Coarse top-level intervals; recursive exact subdivision is deterministic.
TARGETS=[
 (Fraction(0),Fraction(1,10)),
 (Fraction(1,10),Fraction(3,20)),
 (Fraction(3,20),Fraction(17,100)),
 (Fraction(17,100),Fraction(1793,10000)),
 (Fraction(899,5000),Fraction(1,5)),
 (Fraction(1,5),Fraction(1,4)),
 (Fraction(1,4),Fraction(3,10)),
 (Fraction(3,10),Fraction(17,50)),
 (Fraction(17,50),Fraction(9,25)),
 (Fraction(9,25),Fraction(72213,200000)),  # 0.36 to 0.361065 > D_infty
]


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--piece',type=int);ap.add_argument('--lo');ap.add_argument('--hi')
    a=ap.parse_args()
    targets=[(Fraction(a.lo),Fraction(a.hi))] if a.lo else ([TARGETS[a.piece]] if a.piece is not None else TARGETS)
    rec=[]
    for lo,hi in targets:rec+=certify(lo,hi)
    print(f'DONE-N9-Q-MEAN-ENVELOPE pieces={len(rec)}')

if __name__=='__main__':main()
