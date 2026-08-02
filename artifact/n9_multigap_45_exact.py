#!/usr/bin/env python3
"""Corrected exact certificate for the n=9 (4,5) two-zero orbit.

This replaces the false statement that C45(r,t) is increasing for every t>0.
Uniqueness follows instead from Descartes' rule: C45 has coefficient-sign
pattern +,-,- and therefore exactly one positive root (existence follows from
its endpoint signs).  The script also verifies the complete KKT substitution
and orients Pstat-9 at r=3/2 by an exact positive-root count.
"""
import sympy as sp

r, t = sp.symbols("r t", positive=True)
C_EXPR = r**6*t**12 - r**4*t**5 - 1
C = sp.Poly(C_EXPR, t, r, domain=sp.ZZ)

s = sp.cancel(t * (r**4*t**5 - r**3*t**6 + 1) / (r**4*t**5 + 1))
a = t * (r - t) / r
b = t**2
c = r*t**3
d = t**4*(r - s)
e = r*t**4*s
f = r**2*t**4*(t - s)

A, B, CC, D, E, F = sp.symbols("A B CC D E F")
P = 1/(r*A+B) + A/(r*B) + B/CC + CC/(r*D+E) + D/(r*E+F) + E/(r*F) + F
lift = {A: a, B: b, CC: c, D: d, E: e, F: f}

# The displayed lift satisfies every KKT equation modulo C45.
field = sp.QQ.frac_field(r)
C_t = sp.Poly(C_EXPR, t, domain=field)
for variable in (A, B, CC, D, E, F):
    derivative = sp.cancel(sp.diff(P, variable).subs(lift, simultaneous=True))
    numerator = sp.fraction(derivative)[0]
    assert sp.Poly(numerator, t, domain=field).rem(C_t).is_zero

# For each r>0 there is exactly one positive t-root: signs +,-,- give one
# Descartes sign change, while C(0)=-1 and C(t)->+infinity.
nonzero_coefficients = [r**6, -r**4, -1]
assert [sp.sign(sp.sympify(c).subs(r, 1)) for c in nonzero_coefficients] == [1, -1, -1]

# Exact positivity identities on C45=0.
den = r**4*t**5 + 1
assert sp.cancel((t-s) - r**3*t**7/den) == 0
num_s = sp.factor(sp.fraction(s)[0])
assert sp.Poly(num_s - t*r**3*t**6*(r**3*t**6-1), t, domain=field).rem(C_t).is_zero
num_rs = sp.factor(sp.fraction(sp.cancel(r-s))[0])
expected_rs = r**3*t**5*(r**2-r*t+t**2) + (r-t)
assert sp.expand(num_rs - expected_rs) == 0
# Since (r^3 t^6)^2=r^4 t^5+1>1 on C45, s>0.  Also t-s>0.
# Therefore all recovered coordinates are positive exactly when a>0, i.e. t<r.

# With a unique positive root, t_root<r iff C45(r,r)>0.
Cr = sp.factor(C_EXPR.subs(t, r))
assert Cr == r**18-r**9-1
# Thus admissibility is r^9>(1+sqrt(5))/2, a connected interval contained in r>1.

P_NORMALISED = sp.factor(sp.cancel((1+r)*P.subs(lift, simultaneous=True)))
claimed = (1+r)*(r**6*t**12 + 6*r**4*t**5 - 3*r**3*t**6 + 1)/(r**5*t**6)
assert P_NORMALISED == claimed
N9 = sp.Poly(sp.factor(sp.fraction(sp.together(P_NORMALISED-9))[0]), t, r, domain=sp.ZZ)
resultant = sp.Poly(sp.resultant(C_EXPR, N9.as_expr(), t), r, domain=sp.ZZ)
Q30 = resultant.exquo(sp.Poly(-r**72, r, domain=sp.ZZ))
assert Q30.degree() == 30 and Q30.count_roots(1, sp.oo) == 0

# Exact sign orientation at r=3/2: N9 has no positive t-root and is positive
# at t=1, hence it is positive at the unique positive C45 root.
r0 = sp.Rational(3, 2)
N9_sample = sp.Poly(N9.as_expr().subs(r, r0), t, domain=sp.QQ)
assert N9_sample.count_roots(0, sp.oo) == 0 and N9_sample.eval(1) > 0

print("[OK] C45 has exactly one positive t-root for every r>0 (Descartes + endpoint signs).")
print("[OK] The exact recovered lift satisfies all KKT equations.")
print("[OK] The lift is positive exactly for t<r, equivalently r^18-r^9-1>0.")
print("[OK] Res_t(C45,Pstat-9)=-r^72 Q30 and Q30 has no root for r>1.")
print("[OK] The exact r=3/2 sample orients the admissible branch above 9.")
print("DONE-MULTIGAP-45-FIXED")
