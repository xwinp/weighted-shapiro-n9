#!/usr/bin/env python3
"""Memory-bounded source-level Hessian certificate for the n=9 one-zero face.

This is the authoritative provenance repair for the former opaque QN/QD/Theta
records. It reconstructs the displayed one-sided KKT recurrence and the exact
edge-weight formulas W23,W24,W34, then proves the load-bearing signs directly:

  Q_(321/1250) < 0 on A in [0,0.17] union [0.19,0.361065],
  d^2/dA^2 Theta(A,sigma(A)) < 0 on A in [0.17,0.19],

where Theta=W23*W24+W23*W34+W24*W34 and sigma(A) is the unique core root.
Together with the exact pitchfork/local coefficient certificate, strict
concavity makes Theta negative throughout the non-palindromic pitchfork collar.

The proof engine is an order-6 Taylor model with 384-bit dyadic interval
coefficients. Every endpoint is an integer divided by 2^384. Multiplication,
reciprocal, truncation remainders and geometric-series tails are rounded
outward with integer floor/ceiling operations. mpmath is used only to choose
rational quadratic predictors; N(A,sigma-U)>0>N(A,sigma+U), every denominator
sign and every final Hessian sign are rechecked by the dyadic proof engine.

The formulas are algebraically regularized at the upper endpoint using
h5*h6=sigma*a6^2*(1-a6), so the certificate does not lose the finite Hessian
limit to an artificial 0/0 interval division.

No stored QN, QD or Theta coefficient table is read by this script.
"""
from __future__ import annotations

from fractions import Fraction as F
from pathlib import Path
import argparse, json, subprocess, sys, time
import mpmath as mp

HERE=Path(__file__).resolve().parent
mp.mp.dps=70

PREC=384
SCALE=1<<PREC
ORDER=6


def floor_div(a:int,b:int)->int:return a//b
def ceil_div(a:int,b:int)->int:return -((-a)//b)
def qfloor(q:F)->int:return floor_div(q.numerator*SCALE,q.denominator)
def qceil(q:F)->int:return ceil_div(q.numerator*SCALE,q.denominator)
def mul_up(a:int,b:int)->int:return ceil_div(a*b,SCALE)


class Interval:
    __slots__=('lo','hi')
    def __init__(self,x=0,y=None,raw=False):
        if raw:
            self.lo=int(x);self.hi=int(x if y is None else y)
        else:
            x=x if isinstance(x,F) else F(x)
            y=x if y is None else (y if isinstance(y,F) else F(y))
            self.lo=qfloor(x);self.hi=qceil(y)
        if self.lo>self.hi:raise ValueError('reversed interval')
    @classmethod
    def raw(cls,a,b=None):return cls(a,b,True)
    def __add__(self,o):o=iv(o);return Interval.raw(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self):return Interval.raw(-self.hi,-self.lo)
    def __sub__(self,o):return self+(-iv(o))
    def __rsub__(self,o):return iv(o)-self
    def __mul__(self,o):
        o=iv(o);v=(self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi)
        return Interval.raw(floor_div(min(v),SCALE),ceil_div(max(v),SCALE))
    __rmul__=__mul__
    def inv(self):
        if self.lo<=0<=self.hi:raise ZeroDivisionError(self.floats())
        return Interval.raw(floor_div(SCALE*SCALE,self.hi),ceil_div(SCALE*SCALE,self.lo))
    def __truediv__(self,o):return self*iv(o).inv()
    def __rtruediv__(self,o):return iv(o)*self.inv()
    def __pow__(self,n:int):
        if n<0:return self.inv()**(-n)
        r=Interval(1);q=self
        while n:
            if n&1:r=r*q
            q=q*q;n//=2
        return r
    def mag(self)->int:return max(abs(self.lo),abs(self.hi))
    def floats(self):return self.lo/SCALE,self.hi/SCALE


def iv(x):return x if isinstance(x,Interval) else Interval(x)


class Taylor:
    """Bivariate Taylor model in normalized variables z,w in [-1,1]."""
    __slots__=('terms','rem')
    def __init__(self,c=0,terms=None,rem=0):
        self.terms={}
        if terms:
            for k,v in terms.items():
                z=iv(v)
                if z.lo or z.hi:self.terms[k]=z
        if c!=0:self.terms[(0,0)]=self.terms.get((0,0),Interval(0))+iv(c)
        self.rem=int(rem)
    def copy(self):return Taylor(terms=self.terms,rem=self.rem)
    def __add__(self,o):
        o=tm(o);z=self.copy();z.rem+=o.rem
        for k,v in o.terms.items():z.terms[k]=z.terms.get(k,Interval(0))+v
        return z
    __radd__=__add__
    def __neg__(self):return Taylor(terms={k:-v for k,v in self.terms.items()},rem=self.rem)
    def __sub__(self,o):return self+(-tm(o))
    def __rsub__(self,o):return tm(o)-self
    def poly_mag(self):return sum(v.mag() for v in self.terms.values())
    def range(self):
        c=self.terms.get((0,0),Interval(0))
        rad=self.rem+sum(v.mag() for k,v in self.terms.items() if k!=(0,0))
        return Interval.raw(c.lo-rad,c.hi+rad)
    def __mul__(self,o):
        o=tm(o);out={};discard=0
        for (i,j),a in self.terms.items():
            for (k,l),b in o.terms.items():
                c=a*b
                if i+j+k+l<=ORDER:out[(i+k,j+l)]=out.get((i+k,j+l),Interval(0))+c
                else:discard+=c.mag()
        rem=(discard+mul_up(self.poly_mag(),o.rem)+mul_up(o.poly_mag(),self.rem)
             +mul_up(self.rem,o.rem))
        return Taylor(terms=out,rem=rem)
    __rmul__=__mul__
    def inv(self):
        c0=self.terms.get((0,0),Interval(0));ci=(c0.lo+c0.hi)//2
        if ci==0:raise ZeroDivisionError('zero Taylor center')
        cinv=Interval.raw(floor_div(SCALE*SCALE,ci),ceil_div(SCALE*SCALE,ci))
        delta=self-Taylor(terms={(0,0):Interval.raw(ci,ci)})
        q=delta*cinv;rho=q.range().mag()
        if rho>=SCALE:raise ZeroDivisionError(('geometric radius',rho/SCALE,self.range().floats()))
        out=Taylor(1);power=Taylor(1)
        for n in range(1,ORDER+1):
            power=power*q;out=out+((-1 if n&1 else 1)*power)
        out=out*cinv
        num=(SCALE**3)*(rho**(ORDER+1))
        den=abs(ci)*(SCALE**(ORDER+1))*(SCALE-rho)
        out.rem+=ceil_div(num,den)
        return out
    def __truediv__(self,o):return self*tm(o).inv()
    def __rtruediv__(self,o):return tm(o)*self.inv()
    def __pow__(self,n:int):
        if n<0:return self.inv()**(-n)
        r=Taylor(1);q=self
        while n:
            if n&1:r=r*q
            q=q*q;n//=2
        return r


def tm(x):return x if isinstance(x,Taylor) else Taylor(x)


class AD2:
    """Second-order AD whose values and derivatives are Taylor models."""
    __slots__=('v','g','h')
    def __init__(self,v,g=(0,0),h=((0,0),(0,0))):
        self.v=tm(v);self.g=tuple(tm(x) for x in g)
        self.h=tuple(tuple(tm(x) for x in row) for row in h)
    def __add__(self,o):
        o=ad(o);return AD2(self.v+o.v,
          tuple(self.g[i]+o.g[i] for i in range(2)),
          tuple(tuple(self.h[i][j]+o.h[i][j] for j in range(2)) for i in range(2)))
    __radd__=__add__
    def __neg__(self):return AD2(-self.v,tuple(-x for x in self.g),tuple(tuple(-x for x in r) for r in self.h))
    def __sub__(self,o):return self+(-ad(o))
    def __rsub__(self,o):return ad(o)-self
    def __mul__(self,o):
        o=ad(o);return AD2(self.v*o.v,
          tuple(self.g[i]*o.v+self.v*o.g[i] for i in range(2)),
          tuple(tuple(self.h[i][j]*o.v+self.v*o.h[i][j]+self.g[i]*o.g[j]+o.g[i]*self.g[j]
                      for j in range(2)) for i in range(2)))
    __rmul__=__mul__
    def inv(self):
        return AD2(1/self.v,tuple(-x/self.v**2 for x in self.g),
          tuple(tuple(2*self.g[i]*self.g[j]/self.v**3-self.h[i][j]/self.v**2
                      for j in range(2)) for i in range(2)))
    def __truediv__(self,o):return self*ad(o).inv()
    def __rtruediv__(self,o):return ad(o)*self.inv()
    def __pow__(self,n:int):
        if n<0:return self.inv()**(-n)
        r=AD2(1);q=self
        while n:
            if n&1:r=r*q
            q=q*q;n//=2
        return r


def ad(x):return x if isinstance(x,AD2) else AD2(x)


DATA=json.loads((HERE/'n9_core_N_terms.json').read_text())
assert (DATA['degA'],DATA['degS'],len(DATA['terms']))==(56,52,1107)
ROWS={}
for i,j,c in DATA['terms']:ROWS.setdefault(int(j),{})[int(i)]=int(c)
MAXJ=max(ROWS)


def unipoly(coeffs,x,ad_mode=False):
    z=ad(0) if ad_mode else tm(0)
    for i in range(max(coeffs),-1,-1):z=z*x+coeffs.get(i,0)
    return z


def core_eval(A,S,ad_mode=False):
    z=ad(0) if ad_mode else tm(0)
    for j in range(MAXJ,-1,-1):z=z*S+unipoly(ROWS.get(j,{0:0}),A,ad_mode)
    return z


def hessian_quantities(A,S):
    """Direct recurrence and algebraically cancelled displayed W formulas."""
    a2=A
    h1=a2  # because a1=1, so h1=a1+a2-1=a2
    h2=S*a2*(1-a2)
    a3=(1-a2)*(1+S*a2)
    h3=(1-a2)*(1+S*a2)**2*(1-S+S*a2)
    C=1-a3+h3
    h4=S*C*C*(1-C)/h3;D=1-C+h4
    h5=S*D*D*(1-D)/h4;a6=1-D+h5
    h6=S*a6*a6*(1-a6)/h5;a7=1-a6+h6
    g=h4
    # Endpoint-regular ratios.  From h5*h6=S*a6^2*(1-a6) and
    # a7=(1-a6)+h6, rho=h5/(S*a6^2)=(1-a6)/h6, so the three
    # apparently singular ratios below have exact finite forms.
    rho=h5/(S*a6*a6)
    a7_over_h6=1+rho
    h6_over_a7=1/a7_over_h6
    delta_over_a7=rho/a7_over_h6
    P23=a6*a7_over_h6+a3/(S*(1-a2))
    T2=(1-a2)*h6_over_a7/(a3*a6)
    T3=g*(1-S*(1-a2))*delta_over_a7/(S**2*C**2*D**2)
    W23=P23*(S+T2-T3)
    W24=((1-S*(1-a2))/(S*C)+delta_over_a7/(S*D))*(g/(S*C*D)-1)
    B34=S+(1-C)*(1-D)/(g*a3*a6)*(S*C*D/g-1)
    P34=g/S*(a6/(D*(1-D))+a3/(C*(1-C)))
    W34=P34*B34
    lam=F(321,1250)
    Q=W23*(1-lam)**2+W34*lam**2+W24
    Theta=W23*W24+W23*W34+W24*W34
    return Q,Theta


NTERMS=[(int(i),int(j),mp.mpf(int(c))) for i,j,c in DATA['terms']]

def nev(a,s,da=0,ds=0):
    z=mp.mpf('0')
    for i,j,c in NTERMS:
        if i<da or j<ds:continue
        f=1
        for k in range(da):f*=i-k
        for k in range(ds):f*=j-k
        z += c*f*a**(i-da)*s**(j-ds)
    return z

def choose_fraction(x,digits=13):return F(str(mp.nstr(x,digits)))

def predictor(a0:F):
    a=mp.mpf(a0.numerator)/a0.denominator
    root=mp.findroot(lambda x:nev(a,x),(.60,.66),tol=mp.mpf('1e-50'),maxsteps=80)
    na,ns=nev(a,root,1,0),nev(a,root,0,1)
    p=-na/ns
    pp=-(nev(a,root,2,0)+2*nev(a,root,1,1)*p+nev(a,root,0,2)*p*p)/ns
    return tuple(choose_fraction(x) for x in (root,p,pp/2))


def variables(lo:F,hi:F,pred,U,ad_mode=True,u_fixed=None):
    a0=(lo+hi)/2;half=(hi-lo)/2
    z=Taylor(terms={(1,0):Interval(half)})
    u=Taylor(u_fixed) if u_fixed is not None else Taylor(terms={(0,1):Interval(U)})
    At=Taylor(a0)+z
    St=Taylor(pred[0])+pred[1]*z+pred[2]*z*z+u
    if not ad_mode:return At,St
    A=AD2(At,(1,0))
    S=AD2(St,(Taylor(pred[1])+2*pred[2]*z,1),((2*pred[2],0),(0,0)))
    return A,S


def root_tube(lo:F,hi:F):
    p=predictor((lo+hi)/2)
    for e in range(15,2,-1):
        U=F(1,10**e)
        Am,Sm=variables(lo,hi,p,U,False,-U)
        Ap,Sp=variables(lo,hi,p,U,False,+U)
        Nm=core_eval(Am,Sm).range();Np=core_eval(Ap,Sp).range()
        sL,sU=Sm.range(),Sp.range()
        if sL.lo>0 and sU.hi<SCALE and Nm.lo>0 and Np.hi<0:
            return p,U,Nm,Np
    raise AssertionError('no exact dyadic root tube')


def certify_q_once(lo:F,hi:F):
    p,U,_,_=root_tube(lo,hi)
    A,S=variables(lo,hi,p,U,True)
    Q,_=hessian_quantities(A,S);q=Q.v.range()
    if q.hi>=0:raise AssertionError(f'Q sign failed on [{lo},{hi}]: {q.floats()}')
    print(f'[Q OK] [{float(lo):.10f},{float(hi):.10f}] U={float(U):.1e} Q_hi={q.hi/SCALE:.6e}')


def q_grid():
    out=[];x=F(0)
    while x<F(3,20):
        y=min(x+F(1,40),F(3,20));out.append((x,y));x=y
    while x<F(4,25):
        y=min(x+F(1,200),F(4,25));out.append((x,y));x=y
    while x<F(17,100):
        y=min(x+F(1,1000),F(17,100));out.append((x,y));x=y
    x=F(19,100)
    while x<F(1,5):
        y=min(x+F(1,1000),F(1,5));out.append((x,y));x=y
    while x<F(9,25):
        y=min(x+F(1,200),F(9,25));out.append((x,y));x=y
    if x<F(72213,200000):out.append((x,F(72213,200000)))
    return out


def certify_theta_concavity(lo:F,hi:F):
    p,U,_,_=root_tube(lo,hi)
    A,S=variables(lo,hi,p,U,True)
    Nad=core_eval(A,S,True)
    _,Theta=hessian_quantities(A,S)
    R=lambda t:t.range()
    Nd,Nu=R(Nad.g[0]),R(Nad.g[1])
    Ndd,Ndu,Nuu=R(Nad.h[0][0]),R(Nad.h[0][1]),R(Nad.h[1][1])
    if Nu.hi>=0:raise AssertionError('N_u is not negative')
    up=-Nd/Nu
    upp=-(Ndd+2*Ndu*up+Nuu*up*up)/Nu
    tpp=(R(Theta.h[0][0])+2*R(Theta.h[0][1])*up
         +R(Theta.h[1][1])*up*up+R(Theta.g[1])*upp)
    print(f'[THETA OK] [{float(lo):.10f},{float(hi):.10f}] U={float(U):.1e}')
    print('[THETA OK] N_u =',Nu.floats(),'u\' =',up.floats(),'u\'\' =',upp.floats())
    print('[THETA OK] d2Theta/dA2 =',tpp.floats())
    if tpp.hi>=0:raise AssertionError('direct Theta is not strictly concave')



def verify_source_identities():
    """Exact, low-degree checks tying the cancelled formulas to the displayed W's.

    This deliberately works in abstract recurrence variables, so it does not
    expand the degree-(56,52) core or create the coefficient swell that caused
    the original provenance failure.
    """
    import sympy as sp
    A0,S0=sp.symbols('A0 S0')
    h1r=A0
    h2r=S0*A0*(1-A0)
    a3r=1-A0+h2r
    h3r=(1-A0)*(1+S0*A0)**2*(1-S0+S0*A0)
    assert sp.cancel(h1r*h2r-S0*A0**2*(1-A0))==0
    assert sp.cancel(h2r*h3r-S0*a3r**2*(1-a3r))==0
    # The N-only sparse record is byte-for-byte the same polynomial as the
    # authoritative core text used by the root-uniqueness certificate.
    A,s=sp.symbols('A s')
    Ptxt=sp.Poly(sp.sympify((HERE/'n9_left_closure_core.txt').read_text(),
                            locals={'A':A,'s':s}),A,s,domain=sp.ZZ)
    Pjson=sp.Poly(sum(sp.Integer(c)*A**i*s**j for i,j,c in DATA['terms']),
                  A,s,domain=sp.ZZ)
    assert Ptxt==Pjson

    S,a2,a3,C,D,a6,a7,g=sp.symbols(
        'S a2 a3 C D a6 a7 g', nonzero=True)
    h2,h3,h4,h5,h6=sp.symbols('h2 h3 h4 h5 h6', nonzero=True)
    W23o=((a6*a7/h6)*(S+h2*h6/(S*a2*a3*a6*a7)
          -h2*h3*h4*h5*h6/(S**4*a2*a3**2*C**2*D**2*a6**2*a7))
          *(1+a2*a3*h6/(h2*a6*a7)))
    W24o=(h2*h3/(S**2*a2*a3**2*C)*(h4/(S*C*D)-1)
          *(1+a2*a3**2*C*h5*h6/(h2*h3*D*a6**2*a7)))
    W34o=((D*a6/h5)*(S+h3*h5/(S*a3*C*D*a6)
          -h3*h4*h5/(S**2*a3*C**2*D**2*a6))
          *(1+a3*C*h5/(h3*D*a6)))
    P23=a6*a7/h6+a3/(S*(1-a2))
    T2=(1-a2)*h6/(a3*a6*a7)
    T3=g*(1-S*(1-a2))*(1-a6)/(S**2*C**2*D**2*a7)
    W23s=P23*(S+T2-T3)
    W24s=((1-S*(1-a2))/(S*C)+(1-a6)/(S*D*a7))*(g/(S*C*D)-1)
    rho=h5/(S*a6**2)
    W23r=(a6*(1+rho)+a3/(S*(1-a2)))*(S+(1-a2)/(a3*a6*(1+rho))
          -g*(1-S*(1-a2))*rho/(S**2*C**2*D**2*(1+rho)))
    W24r=((1-S*(1-a2))/(S*C)+rho/(S*D*(1+rho)))*(g/(S*C*D)-1)
    B34=S+(1-C)*(1-D)/(g*a3*a6)*(S*C*D/g-1)
    P34=g/S*(a6/(D*(1-D))+a3/(C*(1-C)))
    W34s=P34*B34
    rel=sp.Poly(S*a2**2-S*a2+a2+a3-1,a3)
    subs12={h2:S*a2*(1-a2),
            h3:a3**2*(1-a3)/(a2*(1-a2)),h4:g,
            h5:S*D**2*(1-D)/g,
            h6:g*a6**2*(1-a6)/(D**2*(1-D))}
    for old,new in ((W23o,W23s),(W24o,W24s)):
        num=sp.Poly(sp.fraction(sp.cancel((old-new).subs(subs12,simultaneous=True)))[0],a3)
        assert sp.rem(num,rel).is_zero
    subreg={h6:S*a6**2*(1-a6)/h5,
            a7:(1-a6)+S*a6**2*(1-a6)/h5}
    assert sp.cancel((W23s-W23r).subs(subreg,simultaneous=True))==0
    assert sp.cancel((W24s-W24r).subs(subreg,simultaneous=True))==0
    subs34={h3:S*C**2*(1-C)/g,h4:g,h5:S*D**2*(1-D)/g}
    assert sp.cancel((W34o-W34s).subs(subs34,simultaneous=True))==0
    print('[SOURCE OK] one-sided recurrence regularization satisfies the h1/h2 and h2/h3 equations exactly.')
    print('[SOURCE OK] N-only record equals n9_left_closure_core.txt exactly.')
    print('[SOURCE OK] cancelled W23/W24/W34 formulas follow exactly from the recurrence identities.')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--worker',choices=('q','theta'));ap.add_argument('--lo');ap.add_argument('--hi')
    args=ap.parse_args()
    if args.worker:
        lo,hi=F(args.lo),F(args.hi)
        if args.worker=='q':certify_q_once(lo,hi)
        else:certify_theta_concavity(lo,hi)
        return
    verify_source_identities()
    t=time.time();boxes=q_grid()
    for lo,hi in boxes:
        cp=subprocess.run([sys.executable,str(Path(__file__).resolve()),'--worker','q','--lo',str(lo),'--hi',str(hi)],text=True,capture_output=True)
        if cp.stdout:print(cp.stdout,end='')
        if cp.returncode:
            if cp.stderr:print(cp.stderr,file=sys.stderr,end='')
            raise SystemExit(cp.returncode)
    cp=subprocess.run([sys.executable,str(Path(__file__).resolve()),'--worker','theta','--lo','17/100','--hi','19/100'],text=True,capture_output=True)
    if cp.stdout:print(cp.stdout,end='')
    if cp.returncode:
        if cp.stderr:print(cp.stderr,file=sys.stderr,end='')
        raise SystemExit(cp.returncode)
    print(f'[SUMMARY] direct Q boxes={len(boxes)}; Taylor order={ORDER}; dyadic precision={PREC} bits')
    print('[CERT] Q_(321/1250)<0 outside the enlarged pitchfork collar [0.17,0.19].')
    print('[CERT] direct Theta is strictly concave on [0.17,0.19].')
    print('[CERT] QN/QD/Theta cached tables are non-load-bearing cross-check objects.')
    print(f'DONE-N9-QDIR-THETA-SOURCE-EXACT elapsed={time.time()-t:.2f}s')


if __name__=='__main__':main()
