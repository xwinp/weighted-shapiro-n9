#!/usr/bin/env python3
"""Exact centered certificate that the unique non-palindromic core root is
inadmissible after the upper endpoint: a7<0 for A in [0.361065,0.6476].

For an admissible one-sided recurrence all previously occurring denominators
are positive, so the sign of a7 is the sign of its exact numerator.  The core
single-root theorem supplies the unique sigma in (0,1); this script encloses it
in a centered quadratic tube and proves the a7 numerator is negative throughout.
"""
from fractions import Fraction
from pathlib import Path
import json,math,argparse,time,mpmath as mp
from sympy.polys.domains import QQ
from sympy.polys.rings import ring
HERE=Path(__file__).resolve().parent
DATA0=json.loads((HERE/'n9_core_N_terms.json').read_text())
DATA7=json.loads((HERE/'n9_a7_num_terms.json').read_text())
R,d,u=ring('d,u',QQ);mp.mp.dps=80

def build(x):
 ma=x['degA'];ms=x['degS'];rows=[[0]*(ma+1) for _ in range(ms+1)];terms=[]
 for i,j,c in x['terms']:rows[j][i]=int(c);terms.append((i,j,int(c)))
 return rows,ma,ms,terms
N=build(DATA0);P7=build(DATA7)
def ev(T,a,s,da=0,ds=0):
 z=mp.mpf('0')
 for i,j,c in T:
  if i<da or j<ds:continue
  f=1
  for k in range(da):f*=i-k
  for k in range(ds):f*=j-k
  z+=c*f*a**(i-da)*s**(j-ds)
 return z

def root(a):
 lo=mp.mpf(0);hi=mp.mpf(1);flo=ev(N[3],a,lo);fhi=ev(N[3],a,hi);assert flo>0 and fhi<0
 for _ in range(260):
  m=(lo+hi)/2;fm=ev(N[3],a,m)
  if fm>0:lo=m
  else:hi=m
 return (lo+hi)/2

def predictor(a):
 s=root(a);na,ns=ev(N[3],a,s,1,0),ev(N[3],a,s,0,1);p=-na/ns
 pp=-(ev(N[3],a,s,2,0)+2*ev(N[3],a,s,1,1)*p+ev(N[3],a,s,0,2)*p*p)/ns
 return s,p,pp/2

def qr(x):return QQ(x.numerator,x.denominator)
def fr(x,n=14):return Fraction(str(mp.nstr(x,n)))
def shift(row,a0,ma):
 ap=[Fraction(1)]*(ma+1)
 for i in range(1,ma+1):ap[i]=ap[i-1]*a0
 out=R.zero
 for i,c in enumerate(row):
  if c:
   for k in range(i+1):out+=c*math.comb(i,k)*qr(ap[i-k])*d**k
 return out

def compose(M,a0,pred):
 rows,ma,ms,_=M;sh=[shift(r,a0,ma) for r in rows];p=qr(pred[0])+qr(pred[1])*d+qr(pred[2])*d*d+u;z=R.zero
 for j in range(ms,-1,-1):z=z*p+sh[j]
 return z

def powers(x,n):
 q=qr(x);z=[QQ.one]*(n+1)
 for i in range(1,n+1):z[i]=z[i-1]*q
 return z

def bound(P,h,U):
 hp=powers(h,P.degree(d));up=powers(U,P.degree(u));c=QQ.zero;r=QQ.zero
 for (i,j),v in P.items():
  if i==0 and j==0:c+=v
  else:r+=abs(v)*hp[i]*up[j]
 return c-r,c+r

def slice_bound(P,h,uv):
 q=qr(uv);co={}
 for (i,j),v in P.items():co[i]=co.get(i,QQ.zero)+v*q**j
 hh=qr(h);pw=QQ.one;c=co.get(0,QQ.zero);r=QQ.zero
 for i in range(1,max(co)+1):pw*=hh;r+=abs(co.get(i,QQ.zero))*pw
 return c-r,c+r

def dec(q):return float(mp.mpf(int(q.numerator))/mp.mpf(int(q.denominator)))
def certify(lo,hi,depth=0):
 a0=(lo+hi)/2;h=(hi-lo)/2;aa=mp.mpf(a0.numerator)/a0.denominator;pred=tuple(fr(x) for x in predictor(aa));t=time.time()
 PN=compose(N,a0,pred);P=compose(P7,a0,pred);chosen=None
 for e in range(13,2,-1):
  U=Fraction(1,10**e);nm=slice_bound(PN,h,-U);np=slice_bound(PN,h,U)
  if nm[0]>0 and np[1]<0:chosen=(U,nm,np);break
 if chosen:
  U,nm,np=chosen;pb=bound(P,h,U);ok=pb[1]<0
 else:ok=False
 if not ok:
  if depth>=16 or hi-lo<=Fraction(1,10**7):raise AssertionError((lo,hi, chosen, pb if chosen else None))
  m=(lo+hi)/2;return certify(lo,m,depth+1)+certify(m,hi,depth+1)
 print(f'[OK] A=[{dec(lo):.10f},{dec(hi):.10f}] U={dec(U):.1e} a7num_hi={dec(pb[1]):.6e} {time.time()-t:.1f}s')
 return [(lo,hi)]
TARGETS=[(Fraction('0.36106449'),Fraction('0.37')),(Fraction('0.37'),Fraction('0.45')),(Fraction('0.45'),Fraction('0.55')),(Fraction('0.55'),Fraction('0.6476'))]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--piece',type=int);a=ap.parse_args();ts=TARGETS if a.piece is None else [TARGETS[a.piece]];r=[]
 for x,y in ts:r+=certify(x,y)
 print('DONE-N9-A7-NO-REENTRY pieces=',len(r))
if __name__=='__main__':main()
