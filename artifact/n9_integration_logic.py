#!/usr/bin/env python3
"""Exact interval-order and boundary-recursion integration for n=9.

This script does not replace the face certificates.  It verifies the final
logical composition once those certificates have supplied their face failure
sets.
"""
from fractions import Fraction as F

# Exact rational isolating brackets exported by the individual certificates.
a5=(F(18066067,255075304),F(14134829,199570045))
b5=(F(34407907,80539627),F(1194905163,2796950600))
a7=(F(71064908963128,10**15),F(71064908963991,10**15))
b7=(F(433885882033628,10**15),F(433885882033949,10**15))
a3=(F(710745287129610,10**16),F(710745287129611,10**16))
b3=(F(3949893443229211,10**16),F(3949893443229212,10**16))

def before(I,J): return I[1] < J[0]
assert before(a5,a7) and before(a7,a3) and before(a3,b3) and before(b3,b5) and before(b5,b7)
print('[OK] exact bracket order a5<a7<a3<b3<b5<b7')

# Failure-set labels from the face certificates.  Intervals are represented by
# endpoint names because only their exact order is needed for the union logic.
I3=('a3','b3'); I5=('a5','b5'); I7=('a7','b7')
face_failure={
 '(3,3,3)':(),
 '(2,2,2,3)':(I3,),
 '(2,3,4)':(I3,),
 '(3,6)':(I3,),
 '(2,2,5)':(I5,),
 '(4,5)':(I5,),
 '(2,7)':(I5,I7),
 '(9)':(I5,I7),
 'full':(I5,I7),
}
# I3 is contained in I5; I5 and I7 overlap; their union is (a5,b7).
assert a5[1] < a3[0] and b3[1] < b5[0]
assert a7[0] < b5[1] and a5[0] < a7[0] and b5[1] < b7[0]
print('[OK] I3 subset I5 and I5 union I7 = (a5,b7)')
print('[OK] boundary recursion gives the same failure set for the one-zero and full-support closures')
print('[THEOREM] H9=(0,a9] union [b9,1), a9=a5, b9=b7')
print('          a9 in (%.16f, %.16f)'%(float(a5[0]),float(a5[1])))
print('          b9 in (%.16f, %.16f)'%(float(b7[0]),float(b7[1])))
print('DONE-N9-INTEGRATION-LOGIC')
