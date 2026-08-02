#!/usr/bin/env python3
"""Exact ordering of all n=9 one-gap failure endpoints."""
import os,sys
sys.path.insert(0,os.path.dirname(__file__))
import n9_l3_exact as L3
import n9_l5_exact as L5
import n9_l7_exact_structure as L7
# L3 brackets
I3a=(L3.aL,L3.aU); I3b=(L3.bL,L3.bU)
I5a=L5.A5_INTERVAL; I5b=L5.B5_INTERVAL
I7a=(L7.rlo1/(1+L7.rlo1),L7.rhi1/(1+L7.rhi1))
I7b=(L7.rlo2/(1+L7.rlo2),L7.rhi2/(1+L7.rhi2))
assert I5a[1] < I7a[0] < I7a[1] < I3a[0]
assert I3b[1] < I5b[0] < I5b[1] < I7b[0]
# In particular I5 and I7 overlap, and their union is one open interval.
assert I7a[1] < I5b[0]
A9_INTERVAL=I5a; B9_INTERVAL=I7b
print('[OK] exact endpoint order: a5 < a7 < a3 < b3 < b5 < b7')
print('[OK] I5 union I7 = (a5,b7), so every p in the candidate band has a boundary witness <9')
print(f'     a9=a5 in ({float(I5a[0]):.16f},{float(I5a[1]):.16f})')
print(f'     b9=b7 in ({float(I7b[0]):.16f},{float(I7b[1]):.16f})')
print('DONE-ENDPOINT-ORDER')
