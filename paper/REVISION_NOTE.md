# Audited PDF revision note

The theorem and endpoint values are unchanged. Three pages were updated after the complete artifact audit:

- Page 12: Proposition 7.3 now states the authoritative source-level Hessian proof. It records direct reconstruction of the KKT recurrence and `W23,W24,W34`, exact dyadic Taylor-model proof of `Q_(321/1250)<0` outside the enlarged collar, and direct strict concavity of `Theta` on `A in [0.17,0.19]`.
- Page 13: the final paragraph of Proposition 7.3 now records the exact no-reentry seam certificate on `A in [0.6476,0.6477]` and the exact core endpoint enclosure `r_52 in (0.6476,0.6477)`.
- Page 14: the reproducibility section identifies `n9_qdir_theta_builder_exact.py` as the authoritative source-level Hessian certificate and marks the older `QN/QD/Theta` coefficient records as redundant cross-checks.

A render-level comparison against the submitted PDF confirms that pages 1-11 and 15 are byte-render identical; only pages 12-14 changed.

The corresponding semantic LaTeX replacements are recorded in `SOURCE_PATCHES.md`.
