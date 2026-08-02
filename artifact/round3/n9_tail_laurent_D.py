#!/usr/bin/env python3
import sympy as sp
from pathlib import Path
Ds=sp.symbols('D');K=sp.QQ.frac_field(Ds);D=K.gens[0];C=1-2*D**2+D**3
MIN=-4;MAX=4
class S:
 __slots__=('c',)
 def __init__(self,c=None):
  d={}
  for k,v in (c or {}).items():
   z=cv(v)
   if z!=0:d[int(k)]=z
  self.c=d
 def __add__(self,o):
  o=ss(o);d=dict(self.c)
  for k,v in o.c.items():d[k]=d.get(k,K.zero)+v
  return S(d)
 __radd__=__add__
 def __neg__(self):return S({k:-v for k,v in self.c.items()})
 def __sub__(self,o):return self+(-ss(o))
 def __rsub__(self,o):return ss(o)-self
 def __mul__(self,o):
  o=ss(o);d={}
  for i,a in self.c.items():
   for j,b in o.c.items():
    k=i+j
    if MIN<=k<=MAX:d[k]=d.get(k,K.zero)+a*b
  return S(d)
 __rmul__=__mul__
 def inv(self):
  v=min(self.c);f0=self.c[v];q={0:1/f0};nmax=MAX+v
  for n in range(1,max(0,nmax)+1):
   z=K.zero
   for i in range(1,n+1):z+=self.c.get(v+i,K.zero)*q[n-i]
   q[n]=-z/f0
  return S({-v+n:a for n,a in q.items()})
 def __truediv__(self,o):return self*ss(o).inv()
 def __rtruediv__(self,o):return ss(o)*self.inv()
 def __pow__(self,n):
  if n<0:return self.inv()**(-n)
  z=S({0:1});q=self
  while n:
   if n&1:z=z*q
   q=q*q;n//=2
  return z
 def val(self):return min(self.c) if self.c else 999
 def coeff(self,k):return self.c.get(k,K.zero)
def cv(x):return x if isinstance(x,type(D)) else K.from_sympy(sp.sympify(x))
def ss(x):return x if isinstance(x,S) else S({0:x})
e=S({1:1});t=1-e;v=C+D-1 # = D(1-D)^2
sig=t*v/(D*(1-D))
a3=1-C+sig*C**2*(1-C)/v
a6=1-D+sig*D**2*(1-D)/v
a2=1-a3+sig*a3**2*(1-a3)/(a3+C-1)
a7=1-a6+sig*a6**2*(1-a6)/(a6+D-1)
print('vals',a2.val(),a3.val(),a6.val(),a7.val(),flush=True)
h2=a2+a3-1;h3=a3+C-1;h4=ss(v);h5=D+a6-1;h6=a6+a7-1
print('hvals',h2.val(),h3.val(),h4.val(),h5.val(),h6.val(),flush=True)
W23=((a6*a7/h6)*(sig+h2*h6/(sig*a2*a3*a6*a7)-h2*h3*h4*h5*h6/(sig**4*a2*a3**2*C**2*D**2*a6**2*a7))*(1+a2*a3*h6/(h2*a6*a7)))
print('W23 done',flush=True)
W24=(h2*h3/(sig**2*a2*a3**2*C)*(h4/(sig*C*D)-1)*(1+a2*a3**2*C*h5*h6/(h2*h3*D*a6**2*a7)))
print('W24 done',flush=True)
W34=((D*a6/h5)*(sig+h3*h5/(sig*a3*C*D*a6)-h3*h4*h5/(sig**2*a3*C**2*D**2*a6))*(1+a3*C*h5/(h3*D*a6)))
print('W34 done',flush=True)
for n,w in [('W23',W23),('W24',W24),('W34',W34)]:print(n,'val',w.val(),'c0',w.coeff(0),flush=True)
Th=W23*W24+W23*W34+W24*W34;TL=Th.coeff(0);expr=sp.factor(K.to_sympy(TL))
print('ThetaLimit=',expr,flush=True)
num,den=sp.fraction(expr);print('num=',sp.factor(num));print('den=',sp.factor(den))
open(Path(__file__).resolve().parent/'n9_tail_theta_limit_expr.txt','w').write(str(expr))
