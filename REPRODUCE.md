# Reproduce the n=9 audited certificate

Core environment:

```text
Python >= 3.11
SymPy == 1.14.0
mpmath == 1.3.0
```

From the package root:

```bash
cd artifact
python run_n9_integration.py --profile full
```

The command runs the authoritative proof chain and the retained redundant cache cross-checks. A successful run ends with:

```text
DONE-N9-INTEGRATION profile=full scripts=30 failures=0
```

The authoritative source-level repair for the non-palindromic Hessian can also be run alone:

```bash
cd artifact/round3
python n9_qdir_theta_builder_exact.py
```

It reads no cached `QN`, `QD`, or `Theta` coefficient table.

The archived reference output is `artifact/logs/full_exhaustive.log`. Verify package bytes from the package root with:

```bash
sha256sum -c SHA256SUMS.txt
```

Nested manifests may additionally be checked with:

```bash
(cd artifact && sha256sum -c SHA256SUMS_ROOT.txt)
(cd artifact/round3 && sha256sum -c SHA256SUMS.txt)
```
