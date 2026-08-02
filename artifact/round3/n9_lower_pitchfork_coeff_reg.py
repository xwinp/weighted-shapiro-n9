#!/usr/bin/env python3
from __future__ import annotations
import importlib.util,sys
from pathlib import Path
import sympy as sp
import mpmath as mp
from mpmath import iv
mp.mp.dps=100;iv.dps=90
# load G,S
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('gs',HERE/'n9_nonpal_GS_reconstruction.py');gs=importlib.util.module_from_spec(spec);spec.loader.exec_module(gs)
GT=[(tuple(m),int(c)) for m,c in gs.G.terms()];ST=[(tuple(m),int(c)) for m,c in gs.S.terms()]
class AD2:
 __slots__=('v','g','h')
 def __init__(self,v,g=None,h=None):self.v=v;self.g=tuple(g or (0,0,0));self.h=tuple(tuple(r) for r in (h or ((0,0,0),(0,0,0),(0,0,0))))
 def __add__(self,o):o=ad(o,self.v);return AD2(self.v+o.v,[self.g[i]+o.g[i] for i in range(3)],[[self.h[i][j]+o.h[i][j] for j in range(3)] for i in range(3)])
 __radd__=__add__
 def __neg__(self):return AD2(-self.v,[-x for x in self.g],[[-x for x in r] for r in self.h])
 def __sub__(self,o):return self+(-ad(o,self.v))
 def __rsub__(self,o):return ad(o,self.v)-self
 def __mul__(self,o):
  o=ad(o,self.v);return AD2(self.v*o.v,[self.g[i]*o.v+self.v*o.g[i] for i in range(3)],[[self.h[i][j]*o.v+self.v*o.h[i][j]+self.g[i]*o.g[j]+o.g[i]*self.g[j] for j in range(3)] for i in range(3)])
 __rmul__=__mul__
 def inv(self):return AD2(1/self.v,[-x/self.v**2 for x in self.g],[[2*self.g[i]*self.g[j]/self.v**3-self.h[i][j]/self.v**2 for j in range(3)] for i in range(3)])
 def __truediv__(self,o):return self*ad(o,self.v).inv()
 def __rtruediv__(self,o):return ad(o,self.v)*self.inv()
 def __pow__(self,n):
  if n<0:return self.inv()**(-n)
  z=AD2(self.v*0+1);q=self
  while n:
   if n&1:z=z*q
   q=q*q;n//=2
  return z
def ad(x,like):return x if isinstance(x,AD2) else AD2(like*0+x)
def peval(ts,x,y,s):
 mx=max(m[0] for m,c in ts);my=max(m[1] for m,c in ts);mz=max(m[2] for m,c in ts)
 xp=[x*0+1];yp=[y*0+1];zp=[s*0+1]
 for _ in range(mx):xp.append(xp[-1]*x)
 for _ in range(my):yp.append(yp[-1]*y)
 for _ in range(mz):zp.append(zp[-1]*s)
 r=x*0
 for (i,j,k),c in ts:r+=c*xp[i]*yp[j]*zp[k]
 return r
def gs_ad(vv,xx,tt):
 z=((0,0,0),(0,0,0),(0,0,0));v=AD2(vv,(1,0,0),z);x=AD2(xx,(0,1,0),z);t=AD2(tt,(0,0,1),z)
 X=1+v;Y=((1+v)**2-(1-v)**2*x**2)/4;D=(1+v-(1-v)*x)/2;s=t*v/(D*(1-D))
 return peval(GT,X,Y,s),peval(ST,X,Y,s)
def theta_ad(vv,xx,tt):
 z=((0,0,0),(0,0,0),(0,0,0));v=AD2(vv,(1,0,0),z);x=AD2(xx,(0,1,0),z);t=AD2(tt,(0,0,1),z)
 C=(1+v+(1-v)*x)/2;D=(1+v-(1-v)*x)/2;s=t*v/(D*(1-D));gap=C+D-1
 a3=1-C+s*C**2*(1-C)/gap;a6=1-D+s*D**2*(1-D)/gap
 a2=1-a3+s*a3**2*(1-a3)/(a3+C-1);a7=1-a6+s*a6**2*(1-a6)/(a6+D-1)
 h2=a2+a3-1;h3=a3+C-1;h4=C+D-1;h5=D+a6-1;h6=a6+a7-1
 W23=((a6*a7/h6)*(s+h2*h6/(s*a2*a3*a6*a7)-h2*h3*h4*h5*h6/(s**4*a2*a3**2*C**2*D**2*a6**2*a7))*(1+a2*a3*h6/(h2*a6*a7)))
 W24=(h2*h3/(s**2*a2*a3**2*C)*(h4/(s*C*D)-1)*(1+a2*a3**2*C*h5*h6/(h2*h3*D*a6**2*a7)))
 W34=((D*a6/h5)*(s+h3*h5/(s*a3*C*D*a6)-h3*h4*h5/(s**2*a3*C**2*D**2*a6))*(1+a3*C*h5/(h3*D*a6)))
 return W23*W24+W23*W34+W24*W34
# exact T17 and linear lift relation
tau,v=sp.symbols('tau v')
T17=sp.Poly(384*tau**17-3328*tau**16+13600*tau**15-34048*tau**14+59272*tau**13-81368*tau**12+103840*tau**11-133680*tau**10+158640*tau**9-154708*tau**8+118136*tau**7-69164*tau**6+29754*tau**5-8698*tau**4+1310*tau**3+152*tau**2-94*tau+13,tau,domain=sp.ZZ)
# reconstruct palindromic Gq,Sq and subresultant
X0=1+v;Y0=(1+v)**2/4;sig0=4*tau*v/(1-v**2)
def pp(P):return sp.Poly(sp.fraction(sp.cancel(P.as_expr().subs({gs.X:X0,gs.Y:Y0,gs.sigma:sig0})))[0],v,tau,domain=sp.ZZ)
G0,S0=pp(gs.G),pp(gs.S);gg=sp.gcd(G0,S0);Gq,Sq=G0.exquo(gg),S0.exquo(gg)
subs=sp.subresultants(Gq.as_expr(),Sq.as_expr(),v);Lraw=sp.Poly(subs[-2],v,tau,domain=sp.ZZ);pref=sp.Poly(2**31*tau**15*(tau-1)**11,v,tau,domain=sp.ZZ);L=Lraw.exquo(pref)
Lv=sp.Poly(L.as_expr(),v,domain=sp.ZZ[tau]);av=sp.Poly(Lv.coeff_monomial(v),tau,domain=sp.ZZ);bv=sp.Poly(Lv.coeff_monomial(1),tau,domain=sp.ZZ)
# very tight rational isolation
scale=10**35;tc=mp.mpf('0.84937826867051342224480876468991583')
loi=sp.Rational(int(mp.floor(tc*scale))-2,scale);hii=sp.Rational(int(mp.floor(tc*scale))+3,scale)
assert T17.count_roots(loi,hii)==1
# rational Horner interval for v=-b/a
from fractions import Fraction
def mul(A,B):
 z=[A[0]*B[0],A[0]*B[1],A[1]*B[0],A[1]*B[1]];return min(z),max(z)
def add(A,B):return A[0]+B[0],A[1]+B[1]
def ev(P,I):
 r=(Fraction(0),Fraction(0))
 for c in P.all_coeffs():r=add(mul(r,I),(Fraction(int(c)),Fraction(int(c))))
 return r
TI=(Fraction(int(loi.p),int(loi.q)),Fraction(int(hii.p),int(hii.q)));AI,BI=ev(av,TI),ev(bv,TI);assert not(AI[0]<=0<=AI[1]);vals=[-x/y for x in BI for y in AI];VI=(min(vals),max(vals))
print('tau I',float(TI[0]),float(TI[1]),'width',float(TI[1]-TI[0]));print('v I',float(VI[0]),float(VI[1]),'width',float(VI[1]-VI[0]))
ratstr=lambda q: f'{q.numerator}/{q.denominator}'
T=iv.mpf([ratstr(TI[0]),ratstr(TI[1])]);V=iv.mpf([ratstr(VI[0]),ratstr(VI[1])]);Z=iv.mpf([0,0])
FG=gs_ad(V,Z,T)
# J unknowns (v,tau), xi parameter index1
J=((FG[0].g[0],FG[0].g[2]),(FG[1].g[0],FG[1].g[2]));det=J[0][0]*J[1][1]-J[0][1]*J[1][0]
print('lower Jacobian det',det)
assert bool(det.a>0) or bool(det.b<0)
yp0=-(J[1][1]*FG[0].g[1]-J[0][1]*FG[1].g[1])/det
yp1=-(-J[1][0]*FG[0].g[1]+J[0][0]*FG[1].g[1])/det
q=(yp0,iv.mpf([1,1]),yp1)
cur=[]
for f in FG:
 z=iv.mpf([0,0])
 for i in range(3):
  for j in range(3):z+=q[i]*f.h[i][j]*q[j]
 cur.append(z)
ypp0=-(J[1][1]*cur[0]-J[0][1]*cur[1])/det
ypp1=-(-J[1][0]*cur[0]+J[0][0]*cur[1])/det
TH=theta_ad(V,Z,T)
th1=TH.g[0]*yp0+TH.g[1]+TH.g[2]*yp1
th2=iv.mpf([0,0])
for i in range(3):
 for j in range(3):th2+=q[i]*TH.h[i][j]*q[j]
th2+=TH.g[0]*ypp0+TH.g[2]*ypp1
coef=th2/2
print('vprime',yp0,'tauprime',yp1);print('vsecond',ypp0,'tausecond',ypp1)
print('Theta',TH.v,'Theta1',th1);print('Theta2/2',coef)
assert bool(coef.b<0)
print('[CERT] lower pitchfork coefficient Theta/xi^2 < 0')
print('DONE')
