# Validation status - audited frozen revision

Validation completed (UTC): 2026-08-02T08:27:13+00:00

## Final single-command result

From `artifact/`, the command

```bash
python run_n9_integration.py --profile full
```

completed with

```text
DONE-N9-INTEGRATION profile=full scripts=30 failures=0
```

All 30 subprocesses exited 0 in this one run. Their combined stdout/stderr is archived verbatim as `logs/full_exhaustive.log`; `logs/full_exhaustive.exit` contains `0`. The sum of the 30 runner-reported subprocess wall times is 2778.40 seconds.

## Environment

- Python: `3.13.5`
- SymPy: `1.14.0`
- mpmath: `1.3.0`
- Platform: `Linux-6.12.13-x86_64-with-glibc2.41`

## Audit closure

- **Finding A:** `round3/n9_a7_no_reentry_seam_exact.py` closes the exact seam `A in [0.6476,0.6477]` beyond the original cover.
- **Finding B:** `round3/n9_qdir_theta_builder_exact.py` reconstructs the recurrence and `W23,W24,W34` from source identities, then proves the load-bearing `Q_lambda` and direct `Theta` signs with order-6, 384-bit dyadic outward-rounded Taylor models. It reads no cached `QN`, `QD`, or `Theta` coefficient table.
- **Finding C:** `n9_multigap_45_exact.py` uses Descartes positive-root uniqueness, exact KKT remainders and an exact sign sample; the false global monotonicity claim is absent.
- **Finding D:** `n9_l7_e_window_complete.py` uses global Sturm root ordering to force every real-positive E lift into the window treated by `n9_l7_e_saddle.py`.

The authoritative direct Hessian builder certified 61 `Q_(321/1250)` boxes through `A=0.361065` and strict concavity of direct `Theta` on `[0.17,0.19]`. The older cached QN/QD mean-envelope and cleared common-numerator collar jobs also passed as explicitly non-load-bearing cross-checks.

All accepted interval signs are derived from exact rational arithmetic or outward-rounded dyadic/decimal-string intervals. Uses of `mpmath.mpf` in the long exact-envelope scripts are confined to choosing predictors or formatting diagnostics; they are not used to accept a proof inequality.

## Reproducibility and document closure

- `CERTIFICATE_INDEX.json` maps theorem obligations to authoritative scripts and lists redundant checks separately.
- The round-3, artifact-root and package-root checksum manifests are regenerated only after all files are frozen.
- The revised PDF has 15 pages, is unencrypted and embeds its fonts. Render comparison with the submitted PDF confines intended changes to pages 12-14.
- `paper/SOURCE_PATCHES.md` records manuscript-level edits; package-root `SOURCE_PATCHES.md` records the complete audit repair inventory.

## Frozen load-bearing hashes

- `logs/full_exhaustive.log`: `1f0428c776cebf552e3a85b03ed7e86e39730adb03bfde3d087b64222b1978ae`
- revised `paper/n9_paper.pdf`: `67b6c8fd1c192568b3ed289daf94ac60e7230c79c4297c484736f1c54634cdb1`
- authoritative B builder: `ced264a4bf0572f6ba7e1580dc64d52c0ab83377c4d0b26c31b6f9df43305502`
- deterministic cached collar tube: `e6016724c2c71ac6587185892db27712b2f0cafbb97ed31eb233df1fefbe8670`

The package-level manifests additionally cover every distributed file.
