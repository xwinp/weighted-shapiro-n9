# n=9 audited revision closure report

Date: 2026-08-02

## Result

The revised certificate tree closes Findings A-D from `n9_full_audit_report.md` without changing the theorem

\[
H_9=(0,a_9]\cup[b_9,1),
\qquad
a_9=0.0708264058366074\ldots,
\qquad
b_9=0.433885882033698\ldots.
\]

## Finding A - no-reentry seam

`artifact/round3/n9_a7_no_reentry_seam_exact.py` proves

- `N(A,0.99)>0` on `A in [0.6476,0.6477]`;
- all 2300 homographically transformed coefficients of the exact `a7` numerator are negative on `A in [0.6476,0.6477]`, `sigma in [0.99,1]`.

Together with `r_52 in (0.6476,0.6477)`, this closes the former seam after the original `[0.36106449,0.6476]` cover.

## Finding B - source provenance of the non-palindromic Hessian

The new authoritative script is

`artifact/round3/n9_qdir_theta_builder_exact.py`.

It does not read `QN`, `QD`, or `n9_theta_uncancel_num_terms.json`. It performs the following chain:

1. Checks that the sparse N-only record is exactly equal to `n9_left_closure_core.txt`.
2. Reconstructs `a2,...,a7` and `h2,...,h6` from the displayed one-sided KKT recurrence.
3. Reconstructs `W23,W24,W34` and proves symbolically that the cancelled formulas used by the low-memory engine are exactly the displayed formulas.
4. Uses the endpoint identities
   `h5*h6=sigma*a6^2*(1-a6)` and `a7=(1-a6)+h6`
   to replace the apparent ratios `a7/h6`, `h6/a7`, `(1-a6)/a7` by exact finite expressions.
5. Proves directly
   `Q_(321/1250)<0` on `[0,0.17] union [0.19,0.361065]`.
6. Proves directly
   `d^2 Theta(A,sigma(A))/dA^2<0` on `[0.17,0.19]`, where
   `Theta=W23*W24+W23*W34+W24*W34`.

The proof engine uses order-6 Taylor models with 384-bit dyadic interval coefficients. Every coefficient endpoint is an integer divided by `2^384`; multiplication, reciprocal, truncation remainder, and geometric-series remainder are rounded outward by integer floor/ceiling operations. `mpmath` is used only to choose rational quadratic predictors. Root-tube signs, denominator signs, and final Hessian signs are rechecked by the dyadic engine.

At the exact reflection-fixed pitchfork, the existing local certificate gives

\[
\Theta/\xi^2<0.
\]

Together with strict concavity, this proves `Theta<0` throughout the enlarged collar `[0.17,0.19]`. Thus the old cached `QN/QD` mean-envelope and common-numerator collar files are retained only as redundant cross-checks; they are not premises of the revised proof.

This exact source-level replacement was used instead of a modular comparison against the old Theta cache because that cache is a separately cleared common numerator, not simply the primitive numerator of the direct rational `Theta`. Claiming direct primitive equality would therefore have been false.

## Finding C - the (4,5) face

`artifact/n9_multigap_45_exact.py` removes the false statement that `C45(r,t)` is increasing for every `t>0`. It instead proves positive-root uniqueness by Descartes' rule, checks every reconstructed KKT derivative modulo `C45`, proves the admissibility conditions, and fixes the value sign with an exact `r=3/2` sample after the no-crossing resultant.

## Finding D - completeness of the E-component window

`artifact/n9_l7_e_window_complete.py` uses global Sturm counts and root ordering for `A_E,D_E,C_E`. The necessary conditions `A_E<0`, `D_E>=0`, `C_E>0` force every real-positive E lift into the single interval already covered by the negative principal-minor certificate.

## Reproducibility/document repairs

- `CERTIFICATE_INDEX.json` now maps mathematical obligations to authoritative scripts and separately identifies redundant cross-checks.
- The package-root `SHA256SUMS.txt` includes the revised paper PDF and the complete artifact tree.
- The vacuous assertion in `n9_l5_exact.py` was replaced by an exact polynomial identity.
- The missing round-1 reference in `n9_l7_exact_structure.py` was replaced by references to scripts present in the package.
- Rigorous interval inputs are constructed directly from exact decimal/rational strings; proof sign tests do not pass through binary floats.
- `n9_pitch_theta_tube_build.py` writes deterministic gzip output (`mtime=0`).
- The revised paper replaces the non-palindromic Hessian paragraph with the direct source-level proof, records the no-reentry seam, and identifies cached `QN/QD/Theta` objects as redundant. Editable semantic patches are recorded in `paper/SOURCE_PATCHES.md`.

## Exhaustive run

The final package stores the output of the single command

```bash
python run_n9_integration.py --profile full
```

in `artifact/logs/full_exhaustive.log`. Final runtime, exit count, environment versions and hashes are recorded in `artifact/VALIDATION_STATUS.md` and the package-root `SHA256SUMS.txt`.
