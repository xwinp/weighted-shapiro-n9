import json,math,time,gzip,mpmath as mp
from pathlib import Path
from fractions import Fraction
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
R,d,u=ring('d,u',QQ)
# load core helper module for predictor
import importlib.util
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('m',HERE/'n9_q_mean_envelope_full_cert.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
a0=Fraction(3591,20000);h=Fraction(1,4000) # 0.17955 +/- .00025
av=mp.mpf(a0.numerator)/a0.denominator
pred=tuple(m.fr(x) for x in m.predictor(av));print('pred',pred)

def qr(x):return QQ(x.numerator,x.denominator)
def make_mat(data):
 ma=data['degA'];ms=data['degS'];rows=[[0]*(ma+1) for _ in range(ms+1)]
 for i,j,c in data['terms']:rows[j][i]=int(c)
 return rows,ma,ms
def shift(row,a0,ma):
 ap=[Fraction(1)]*(ma+1)
 for i in range(1,ma+1):ap[i]=ap[i-1]*a0
 out=R.zero
 for i,c in enumerate(row):
  if c:
   for k in range(i+1):out += c*math.comb(i,k)*qr(ap[i-k])*d**k
 return out
def compose(data):
 rows,ma,ms=make_mat(data);sh=[shift(row,a0,ma) for row in rows];p=qr(pred[0])+qr(pred[1])*d+qr(pred[2])*d*d+u;z=R.zero
 for j in range(ms,-1,-1):z=z*p+sh[j]
 return z
Tdata=json.load(open(HERE/'n9_theta_uncancel_num_terms.json'))
t=time.time();T=compose(Tdata);print('T compose',time.time()-t,'terms',len(T),'degrees',T.degree(d),T.degree(u))
# serialize terms strings
obj={'a0':[a0.numerator,a0.denominator],'h':[h.numerator,h.denominator],'pred':[[x.numerator,x.denominator] for x in pred],'terms':[[i,j,str(c)] for (i,j),c in T.items()]}
import io
with open(HERE/'n9_pitch_theta_tube_terms.json.gz','wb') as raw:
 with gzip.GzipFile(fileobj=raw,mode='wb',compresslevel=9,mtime=0) as gz:
  with io.TextIOWrapper(gz,encoding='utf-8',newline='') as f: json.dump(obj,f,separators=(',',':'))
print('wrote',HERE/'n9_pitch_theta_tube_terms.json.gz')
