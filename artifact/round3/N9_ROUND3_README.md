# Audited round-3 revision note

`n9_qdir_theta_builder_exact.py` is the authoritative source-level certificate for the non-palindromic Hessian signs. It does **not** load `QN`, `QD`, or `n9_theta_uncancel_num_terms.json`. It reconstructs the recurrence and edge weights and uses exact 384-bit dyadic outward rounding with order-6 Taylor models. The older cached mean-envelope and common-numerator collar scripts remain as independent redundant checks.

`n9_a7_no_reentry_seam_exact.py` closes the final interval `[0.6476,0.6477]`.

---

# n=9 round-3 audit bundle

This bundle answers the two audit requests: the exact current `G,S` reconstruction,
and a non-Krawczyk centered mean-envelope certificate for the non-palindromic
one-zero branch, including the lower pitchfork and upper endpoint collars.

## 1. Current G,S normalization

Run:

```bash
python n9_nonpal_GS_reconstruction.py
python n9_nonpal_bifurcation_exact.py
python n9_lower_pitchfork_coeff_reg.py
```

The current exact normalization has

```
G: total degree 20, 163 terms,
SHA256(expr) = 48d8021a4a3b38e4dabfb8772361a96b66886d4dba155cdab8a48f678048ed27
S: total degree 21, 196 terms,
SHA256(expr) = e25150840285aaccdc1cbc68661e699a82ef44855feda2163bacb5d3f33293df
```

and verifies

```
num(E_L-E_R) = (C-D) G(C+D,CD,sigma),
num(E_L+E_R) = S(C+D,CD,sigma).
```

On the palindromic axis the exact resultant and last linear subresultant are

```
Res_v(G/v^5,S/v^5) = 2^44 tau^23 (tau-1)^14 T17(tau),
L_raw = 2^31 tau^15 (tau-1)^11 L(v,tau).
```

Thus the `tau^14` value obtained from the 07-30 scratch text belongs to an older
normalization and is not the normalization used by the current pitchfork scripts.

## 2. Core single-root theorem

`n9_nonpal_core_unique_sigma.py` proves by an exact Mobius/Descartes
coefficient-frontier certificate that the irreducible non-palindromic core
`N(A,sigma)=0` has exactly one simple root in `sigma in (0,1)` throughout the
whole candidate admissible A-range.  The last sign-frontier root is larger than
0.6476, whereas `D_infty < 0.361065`.

## 3. Authoritative source-level Hessian certificate

Run:

```bash
python n9_qdir_theta_builder_exact.py
```

This script is the load-bearing provenance certificate. It reads only the exact core `N`, first checks that its sparse record equals `n9_left_closure_core.txt`, reconstructs the one-sided KKT recurrence, and verifies symbolically that its cancelled and endpoint-regular formulas are exactly the displayed `W23,W24,W34`. It then proves, with order-6 Taylor models and 384-bit dyadic outward rounding,

```text
Q_(321/1250) < 0 on [0,0.17] union [0.19,0.361065],
d^2/dA^2 Theta(A,sigma(A)) < 0 on [0.17,0.19].
```

The root predictors are merely heuristics: every root tube, denominator sign and final Hessian sign is rechecked by integer floor/ceiling arithmetic. At the upper endpoint the identities

```text
h5*h6 = sigma*a6^2*(1-a6),
a7 = (1-a6)+h6
```

replace the apparent ratios `a7/h6`, `h6/a7` and `(1-a6)/a7` by finite exact expressions. Combined with the exact negative pitchfork coefficient below, strict concavity proves `Theta<0` throughout the enlarged collar. No stored `QN`, `QD`, or Theta coefficient table is read.

## 4. Redundant cached mean-envelope cross-check

Run:

```bash
python n9_q_mean_envelope_full_cert.py
```

For each rational A interval the script uses

```
sigma = s0 + s1*d + s2*d^2 + u
```

and exact `QQ[d,u]` arithmetic.  It proves

```
N(d,-U) > 0 > N(d,+U)
```

and, throughout the complete root tube,

```
QN_modcore < 0 < QD_modcore.
```

Since

```
Q_(321/1250) = QN_modcore / (781250 QD_modcore)
```

on `N=0`, this gives a fixed negative Hessian direction without evaluating the
full determinant.  It covers

```
[0,0.1793] union [0.1798,0.361065].
```

The stored independent piece log is `n9_q_mean_envelope_full.log`.  The full
run uses exact verification; high-precision floating point is used only to
choose a rational quadratic predictor.  A poor predictor can cause subdivision,
but cannot make an invalid box pass.

The last certified interval `[0.36,0.361065]` contains

```
D_infty in (0.3610644899142,0.3610644899144),
```

so there is no unverified saddle-sign gap at the upper endpoint.

## 5. Redundant cached pitchfork-collar cross-check

Run:

```bash
python n9_pitch_collar_concavity_cert.py
```

The script verifies on the full collar `A in [0.1793,0.1798]`:

```
|u| <= 1e-12,
N_u < 0,
d^2/dA^2 T(A,sigma(A)) in
  (-4.184483476409843, -4.096365492196559).
```

Here `T` is the exact common numerator of the Hessian determinant expression;
its original denominator is positive on the strict admissible KKT domain.
The pitchfork point is a reflection-fixed point of the analytic KKT branch.
Differentiating the KKT equations along the bifurcating anti-symmetric branch
gives a nonzero Hessian null direction, hence `T=0` there.  Reflection invariance
makes `T` even in the anti-symmetric branch parameter, hence `T'=0` at the fixed
point.  Strict concavity therefore gives `T<0` at every non-palindromic point in
the entire collar.

`n9_lower_pitchfork_coeff_reg.py` independently gives the local check

```
Theta/xi^2 in
[-0.015569468899952584, -0.015569468899952357].
```

The large centered coefficient record is compressed as
`n9_pitch_theta_tube_terms.json.gz`.  It can be regenerated exactly by
`n9_pitch_theta_tube_build.py` from `n9_theta_uncancel_num_terms.json`.

## 6. Upper endpoint

Run:

```bash
python n9_tail_endpoint_cert.py
python n9_endpoint_regularity_iv.py
```

These prove the unique algebraic endpoint, the negative limiting Hessian
quantity, and the nonzero regularized endpoint Jacobian.  Combined with the
mean-envelope interval extending past `D_infty`, the whole admissible upper
collar is covered.

## 7. No admissible re-entry after the endpoint

Run:

```bash
python n9_a7_no_reentry_cert.py
```

Using the same exact centered root tubes, the script proves that the exact
numerator of the recursively reconstructed final coordinate `a7` is strictly
negative on

```
A in [0.36106449,0.6476].
```

For any admissible recurrence point the earlier recurrence denominators are
positive, so a negative numerator forces `a7<0`, excluding admissibility.  Thus
the unique algebraic core branch cannot leave the positive domain at
`D_infty` and re-enter later.  The exact endpoint bracket has upper endpoint
`0.3610644899144 < 0.36106449`, so the no-reentry cover begins immediately
after the algebraic endpoint.  The independent piece output is stored in
`n9_a7_no_reentry_full.log`.

## 8. Cross-platform compatibility notes

The integrated package includes two non-mathematical portability fixes:

- `n9_a7_no_reentry_cert.py` permits recursion depth 16 so the approximately
  `5e-7` endpoint seam can be reached deterministically.
- `n9_pitch_collar_concavity_cert.py` converts SymPy/python-flint rational
  numerators and denominators through Python `int`, so both Rational backends
  construct identical `fractions.Fraction` values.

The exact inequalities and accepted boxes are unchanged.
