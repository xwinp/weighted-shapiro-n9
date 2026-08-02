# Exact method used by `n9_qdir_theta_builder_exact.py`

## Purpose

The script replaces the formerly opaque `QN/QD/Theta` provenance by proving the load-bearing Hessian signs directly from the KKT recurrence. It deliberately does not assert a false primitive-polynomial equality with the old cleared cache.

## Source chain

1. The sparse `n9_core_N_terms.json` record is reconstructed as a polynomial and compared exactly with `n9_left_closure_core.txt`.
2. With `a_1=1`, it sets `h_1=a_2` and reconstructs the one-sided recurrence

   \[
   h_{i-1}h_i=\sigma a_i^2(1-a_i),\qquad
   a_{i+1}=1-a_i+h_i.
   \]

   The regularized expressions for the first two steps are checked symbolically against these equations.
3. The displayed formulas for `W23,W24,W34` are copied from the exact local Hessian construction. In abstract recurrence variables, exact rational cancellation and polynomial remainder checks prove that the lower-memory forms used by the interval engine are identical to the displayed forms.
4. Near the upper endpoint, the identities

   \[
   h_5h_6=\sigma a_6^2(1-a_6),\qquad
   a_7=(1-a_6)+h_6
   \]

   give

   \[
   \rho=\frac{h_5}{\sigma a_6^2}=\frac{1-a_6}{h_6},\quad
   \frac{a_7}{h_6}=1+\rho,\quad
   \frac{h_6}{a_7}=\frac1{1+\rho},\quad
   \frac{1-a_6}{a_7}=\frac{\rho}{1+\rho}.
   \]

   These are exact algebraic cancellations, not limiting approximations.

## Dyadic interval representation

Every scalar interval endpoint is stored as an integer divided by `2^384`. Conversion of a rational number uses integer floor or ceiling. Addition is exact at the integer level. Multiplication encloses all four endpoint products and rounds outward by integer division.

No binary floating-point number participates in an accepted sign. `mpmath` is used only to choose a rational quadratic predictor for `sigma(A)`.

## Taylor model

On each interval, write

\[
A=A_0+h z,\qquad
\sigma=s_0+s_1hz+s_2h^2z^2+U w,
\qquad |z|,|w|\le1.
\]

A Taylor model consists of all bivariate monomials of total degree at most six plus one nonnegative uniform remainder radius. During multiplication:

- retained monomials are multiplied with outward-rounded dyadic intervals;
- the magnitudes of discarded degree `>6` monomials are added to the remainder;
- polynomial-remainder and remainder-remainder products are bounded by absolute coefficient sums.

For reciprocal, split a model as `c(1+q)` with exact dyadic centre `c` and prove `|q|<1`. The script evaluates the finite geometric series through degree six and adds the rigorous tail

\[
\frac{|q|^7}{1-|q|}\frac1{|c|}
\]

with integer upward rounding. A denominator whose enclosure contains zero causes the certificate to fail rather than pass heuristically.

## Root tube

For each `A` interval, the unique-root theorem is already exact. The builder chooses `U`, then proves

\[
N(A,\widehat\sigma(A)-U)>0,
\qquad
N(A,\widehat\sigma(A)+U)<0,
\]

and verifies that the complete tube lies in `0<sigma<1`. Uniqueness therefore places the exact algebraic root inside the dyadic Taylor tube.

## Direct Hessian signs

Outside the enlarged pitchfork collar, the builder evaluates

\[
Q_{321/1250}
=W_{23}(1-321/1250)^2+W_{34}(321/1250)^2+W_{24}
\]

directly on 61 exact root tubes and obtains a strictly negative upper bound on every tube. The final tube is `[0.36,0.361065]`, so it passes the algebraic endpoint.

Inside `[0.17,0.19]`, second-order automatic differentiation is applied to both `N` and

\[
\Theta=W_{23}W_{24}+W_{23}W_{34}+W_{24}W_{34}.
\]

For the residual root coordinate `u(A)`, the exact interval formulas are

\[
u'=-\frac{N_A}{N_u},\qquad
u''=-\frac{N_{AA}+2N_{Au}u'+N_{uu}(u')^2}{N_u}.
\]

Substitution into the total second derivative of `Theta` gives

\[
\frac{d^2}{dA^2}\Theta(A,\sigma(A))
\in(-0.44957286990765505,-0.05795282131342463).
\]

The existing exact local pitchfork certificate gives `Theta/xi^2<0`; together with strict concavity this proves `Theta<0` throughout the collar.

## Role of old caches

The old `QN/QD` mean-envelope and cleared common-numerator collar certificates remain in the full profile as redundant cross-checks. They are not read by the authoritative builder and are not premises of the revised proof.
