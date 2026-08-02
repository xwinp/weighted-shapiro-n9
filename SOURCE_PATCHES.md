# Source patches and audit repair inventory

This file records all semantic changes in the audited n=9 revision. The theorem and endpoint values are unchanged.

## A. No-reentry seam

Added `artifact/round3/n9_a7_no_reentry_seam_exact.py` and registered it as an authoritative obligation. It proves, with exact rational coefficient-sign transforms,

- `N(A,0.99)>0` on `A in [0.6476,0.6477]`;
- the reconstructed `a7` numerator is negative on `A in [0.6476,0.6477]`, `sigma in [0.99,1]`.

This closes the former gap between the original cover ending at `0.6476` and the final core frontier `r_52 in (0.6476,0.6477)`.

## B. Source-level Hessian provenance

Added `artifact/round3/n9_qdir_theta_builder_exact.py` as the authoritative Hessian certificate. It:

1. verifies that the sparse core `N` record equals `n9_left_closure_core.txt`;
2. reconstructs the one-sided recurrence and proves the cancelled `W23,W24,W34` expressions from exact identities;
3. proves `Q_(321/1250)<0` on `[0,0.17] union [0.19,0.361065]` using 61 order-6, 384-bit dyadic Taylor boxes;
4. proves strict concavity of direct `Theta=W23*W24+W23*W34+W24*W34` on `[0.17,0.19]`.

The builder reads no cached `QN`, `QD`, or `Theta` coefficient table. The old mean-envelope and cleared common-numerator collar scripts remain only as redundant cross-checks. No false primitive-numerator identity with the old cleared Theta cache is asserted.

## C. The `(4,5)` branch

Replaced the incorrect statement that `C45(r,t)` is globally increasing in `t>0`. The authoritative script now proves:

- exactly one positive `t` root by Descartes' rule and endpoint signs;
- exact KKT back-substitution by zero polynomial remainders;
- positivity/admissibility of the recovered lift;
- absence of a `Pstat=9` crossing and the sign orientation from an exact rational sample.

## D. Complete E-component window

Added `artifact/n9_l7_e_window_complete.py`. Global Sturm root counts and ordering for `A_E,D_E,C_E` force every real-positive E lift into the unique interval already covered by the negative Hessian-minor certificate.

## Reproducibility repairs

- `artifact/CERTIFICATE_INDEX.json` is an obligation-to-script map, with redundant checks separated.
- `artifact/n9_l5_exact.py` contains an actual exact fifth-power identity instead of an inactive conditional assertion.
- The missing round-1 documentation reference in `n9_l7_exact_structure.py` was removed/replaced by in-tree certificate references.
- Proof-sign interval endpoints are constructed from exact rationals, dyadic outward rounding, or decimal strings. High-precision `mpmath` evaluations in exact-envelope scripts only choose predictors and cannot certify a sign.
- `artifact/run_n9_integration.py --profile full` runs 30 scripts, including A-D and the source-level B builder.
- Nested SHA-256 manifests cover `artifact/round3` and the complete artifact tree; the package-root manifest covers the revised PDF, artifact tree, logs and documentation.
- `artifact/VALIDATION_STATUS.md` records the frozen single-command 30/30 run and hashes.
- `artifact/logs/full_exhaustive.log` is the archived combined output of that run.

## Manuscript patches

The distributed PDF already contains the corresponding changes to Proposition 7.3 and Section 9. Editable semantic replacement text is also recorded in `paper/SOURCE_PATCHES.md`.
