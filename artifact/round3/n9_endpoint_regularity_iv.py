from mpmath import iv, mp
iv.dps=80
class AD:
    def __init__(self,v,g): self.v=v; self.g=tuple(g)
    def _c(self,o): return o if isinstance(o,AD) else AD(o,(0,0))
    def __add__(self,o): o=self._c(o); return AD(self.v+o.v,(self.g[0]+o.g[0],self.g[1]+o.g[1]))
    __radd__=__add__
    def __neg__(self): return AD(-self.v,(-self.g[0],-self.g[1]))
    def __sub__(self,o): return self+(-self._c(o))
    def __rsub__(self,o): return self._c(o)+(-self)
    def __mul__(self,o):
        o=self._c(o); return AD(self.v*o.v,(self.g[0]*o.v+self.v*o.g[0],self.g[1]*o.v+self.v*o.g[1]))
    __rmul__=__mul__
    def inv(self): return AD(1/self.v,(-self.g[0]/self.v**2,-self.g[1]/self.v**2))
    def __truediv__(self,o): return self*self._c(o).inv()
    def __rtruediv__(self,o): return self._c(o)*self.inv()
    def __pow__(self,n):
        if n==0:return AD(1,(0,0))
        if n<0:return (self**(-n)).inv()
        r=AD(1,(0,0)); q=self
        while n:
            if n&1:r=r*q
            q=q*q;n//=2
        return r
D0=iv.mpf(['0.3610644899142','0.3610644899144'])
C0=1-2*D0**2+D0**3
C=AD(C0,(iv.mpf([1,1]),iv.mpf([0,0])))
D=AD(D0,(iv.mpf([0,0]),iv.mpf([1,1])))
v=C+D-1
sig=v/(D*(1-D))
a3=1-C+C**2*(1-C)/(D*(1-D))
a2=1-a3+sig*a3**2*(1-a3)/(a3+C-1)
F1=a2+a3-1-sig*a2*(1-a2)
L=D+v/(D*(1-D))
F2=(L-D)-sig*L
J=((F1.g[0],F1.g[1]),(F2.g[0],F2.g[1]))
det=J[0][0]*J[1][1]-J[0][1]*J[1][0]
print('C',C0)
print('F1',F1.v,'F2',F2.v)
print('J',J)
print('det',det)
assert bool(det.a>0) or bool(det.b<0)
print('[CERT] upper endpoint Jacobian nonzero')
