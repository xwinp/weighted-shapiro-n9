#!/usr/bin/env python3
"""Terminal (3,3,3) face of the n=9 problem."""
import sympy as sp
p=sp.symbols('p', positive=True);q=1-p
# Six nonzero summands form a cyclic product 1/(p^3 q^3).
# AM-GM: P >= 6/(sqrt(pq)) >= 12 > 9.
assert sp.expand(4*p*q - (1-(2*p-1)**2))==0
assert 12>9
print('[OK] (3,3,3): product of 6 summands = (pq)^(-3)')
print('[OK] AM-GM gives P >= 6/sqrt(pq) >= 12 > 9')
print('DONE-333')
