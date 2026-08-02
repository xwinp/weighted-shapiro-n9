# Complete audit report — n=9 weighted Shapiro classification

**Audited inputs**

- Paper: `n9_paper(1).pdf`, 15 pages
- Artifact: `artifact.zip`
- Audit date: 2026-08-02

## 1. Executive verdict

### Main mathematical conclusion

**No counterexample or endpoint inconsistency was found.** The claimed result

\[
H_9=(0,a_9]\cup[b_9,1),\qquad
 a_9=0.0708264058366074\ldots,\quad
 b_9=0.433885882033698\ldots
\]

is strongly supported by the exact elimination scripts, Sturm isolations,
endpoint integration, full-support Hessian analysis, and an independent
numerical stress test.

### Current paper + artifact as a complete proof package

**FAIL — major revision required.** I cannot certify the package in its current
form as a complete, self-contained computer-assisted proof. There is one real
coverage seam in the written/artifact proof, one load-bearing coefficient
provenance block that is not reconstructible from the supplied files, and two
additional exact-certificate defects. Three localized defects are repaired by
the accompanying `n9_audit_repairs.zip`; the coefficient-provenance issue
remains unresolved.

This is **not a finding that the theorem is false**. It is a finding that the
submitted proof object does not yet prove everything it claims to prove.

### Referee-style grading

| Category | Verdict |
|---|---|
| Claimed theorem/endpoints | **High confidence; no contradiction found** |
| Ordinary mathematical structure | **Pass, subject to listed repairs** |
| Computer-assisted completeness | **Fail as supplied** |
| Reproducibility/self-containment | **Fail as supplied** |
| PDF typesetting/readability | **Pass** |
| Recommended disposition | **Major revision, not rejection** |

## 2. Integrity, packaging, and environment

### Byte-level checks

- PDF SHA-256: `4dd9b2a19209f25be722e73601cb5be66c13f6627e4a3f13fb03f07e019ac0f6`
- ZIP SHA-256: `fb14f86ff3c9e7a7c9dd1683a01df7b5242d082f7097ed78e2ba9986e0d1257d`
- ZIP test: clean
- Path traversal, duplicate entries, and symbolic links: none
- Root manifest: all 42 listed files match
- Round-3 manifest: all 19 listed files match
- Python compilation: all supplied `.py` files compile

### Runtime environment

- Python 3.13.5
- SymPy 1.14.0
- mpmath 1.3.0
- `python-flint`: absent; it is declared optional

### PDF review

All 15 pages rendered cleanly. Fonts are embedded. I found no clipping,
overlapping text, malformed equations, blank pages, or unreadable figures.

## 3. Execution results

### Primary integration profiles

- **Quick profile:** all 19 scripts exited 0.
- **Reconstruct profile:** all 3 scripts exited 0.
- **Heavy profile:** the 24-piece mean-envelope certificate and the pitchfork
  collar certificate exited 0. The original no-reentry certificate also checks
  its stated range, but that stated range stops too early; see Finding A.
- `round3/n9_tail_laurent_D.py`: exited 0 and reconstructed the endpoint
  Hessian limit.

The full mean-envelope rerun covered

\[
[0,0.1793]\cup[0.1798,0.361065]
\]

in 24 exact rational boxes, with `QN<0<QD` in every accepted tube. The pitchfork
collar rerun certified

\[
\frac{d^2}{dA^2}T(A,\sigma(A))
\in(-4.184483477,-4.096365492)<0.
\]

### Independently reconstructed records

I reconstructed two important stored objects directly from the recurrence:

1. The non-palindromic core `N(A,sigma)` divides the raw endpoint closure with
   zero remainder; every discarded factor was classified as palindromic,
   boundary, or outside the strict positive KKT domain.
2. `n9_a7_num_terms.json` exactly equals the numerator obtained from the final
   reconstructed coordinate `a7`.

Thus the provenance problem described in Finding B is limited to the Hessian
records `QN`, `QD`, and the collar `Theta` numerator, not to all large data
files.

### Numerical stress test

A multi-start minimisation over every dihedral support representative agreed
with the theorem at representative points. It found value 9 outside the claimed
failure band, L=5 witnesses in its lower/middle portion, and L=7 witnesses near
the upper endpoint. This is only a diagnostic, not part of the proof.

## 4. Blocking findings

## Finding A — real uncovered no-reentry seam

**Severity: blocking in the current proof; exactly repairable.**

`round3/n9_nonpal_core_unique_sigma.py` proves that the unique core root exists
for

\[
0<A<r_{52},\qquad r_{52}\in(0.6476,0.6477),
\]

and the actual root is approximately

\[
r_{52}=0.6476777143377235\ldots.
\]

However, `round3/n9_a7_no_reentry_cert.py` proves `a7<0` only through
`A=0.6476`. The paper likewise says that the no-reentry cover reaches
`0.6476`. Therefore the interval

\[
(0.6476,r_{52})
\]

is not covered by the supplied proof. The assertion that the branch cannot
re-enter after the endpoint does not follow from the current artifact.

### Exact repair

The supplied repair script `n9_a7_no_reentry_seam_exact.py` proves, using only
rational coefficient signs, that

\[
N(A,0.99)>0
\]

for `A in [0.6476,0.6477]`, hence the unique root has `sigma>0.99`, and that all
2300 homographically transformed coefficients of the exact `a7` numerator are
strictly negative on

\[
A\in[0.6476,0.6477],\qquad \sigma\in[0.99,1].
\]

This closes the seam without changing the theorem.

**Required manuscript change:** replace the endpoint coverage sentence in
Proposition 7.3 by a statement covering the branch all the way to `r52`, and
add the new script to the heavy profile and certificate index.

## Finding B — load-bearing `QN/QD/Theta` provenance is absent

**Severity: blocking and still unresolved.**

The non-palindromic saddle proof depends on:

- `QN` and `QD` in `round3/n9_core_qdir_coeffs.json`, used to prove the fixed
  direction `Q_{321/1250}<0`;
- `round3/n9_theta_uncancel_num_terms.json`, used to build the pitchfork-collar
  tube and prove strict concavity.

These files contain coefficient arrays but no builder or exact identity checker
that derives them from the displayed KKT recurrence and the stated Hessian
weights `W23`, `W24`, `W34`. In particular,
`n9_pitch_theta_tube_build.py` starts from the already supplied Theta
coefficient record; it does not reconstruct that record from the Hessian.

The package therefore verifies signs of opaque, load-bearing polynomials but
does not verify that those polynomials are the claimed Hessian quantities. This
conflicts with the paper's claim that the large polynomial objects are
reconstructed and not loaded opaquely.

I attempted a direct independent symbolic derivation. It reached the exact
Hessian formulas but was terminated at approximately 3.3 GB before completing
the reduction, so I cannot independently certify these three records from the
current package.

### Required repair

Add a deterministic builder/identity script that:

1. reconstructs `a2,...,a7` and `h1,...,h6` from the recurrence;
2. constructs the exact rational expressions `W23`, `W24`, `W34`;
3. forms
   \[
   Q_{321/1250}=W_{23}(1-321/1250)^2+W_{34}(321/1250)^2+W_{24};
   \]
4. reduces its numerator and denominator modulo `N` and asserts exact equality,
   up to a stated common scalar, with stored `QN` and `QD`;
5. constructs
   \[
   \Theta=W_{23}W_{24}+W_{23}W_{34}+W_{24}W_{34}
   \]
   and asserts exact equality of its primitive numerator with the stored Theta
   coefficient file;
6. regenerates the compressed pitchfork tube from that reconstructed object.

Until this exists and exits 0, the most load-bearing saddle certificate is not
self-contained.

## Finding C — the `(4,5)` certificate contains a false monotonicity claim

**Severity: major certificate error; conclusion repairable.**

`n9_multigap_45_exact.py` states that

\[
C_{45}(r,t)=r^6t^{12}-r^4t^5-1
\]

is strictly increasing for every `t>0`. This is false because

\[
\partial_t C_{45}
=t^4\bigl(12r^6t^7-5r^4\bigr)
\]

is negative for sufficiently small positive `t`. The script's check only tests
that the leading coefficient of the derivative is positive; it does not prove
monotonicity.

The branch uniqueness conclusion is nevertheless true: the nonzero
coefficient signs of `C45` are `+,-,-`, so Descartes' rule gives exactly one
positive root, and existence follows from the endpoint signs. The replacement
`n9_multigap_45_exact_fixed.py` additionally verifies every KKT derivative,
proves positivity of the recovered coordinates, and orients `Pstat-9` exactly
at `r=3/2`.

## Finding D — completeness of the L=7 E-window is asserted but not globally certified

**Severity: major omission; exactly repairable.**

The supplied E-component scripts prove that the relevant Hessian minor is
negative on the stated narrow window, but they do not contain a global argument
excluding a second positive window.

The repair `n9_l7_e_window_complete.py` uses global Sturm counts and the
necessary conditions

\[
A(w)<0,\qquad D(w)\ge0,\qquad C(w)>0
\]

for a real-positive lift. These sign portraits force every such lift into the
single interval

\[
0.5538284932\ldots<w<0.5549581321\ldots,
\]

which is exactly the window covered by the original saddle certificate.

## 5. Reproducibility/documentation mismatches

These do not change the theorem, but the paper's reproducibility claims should
be corrected.

1. Section 9 says a package-root `SHA256SUMS.txt` covers the paper and complete
   artifact tree. The ZIP actually contains only the `artifact/` directory and
   `artifact/SHA256SUMS_ROOT.txt`; the paper is not inside the ZIP or covered by
   that manifest.
2. Section 9 says every proof obligation is mapped to its authoritative script
   in `CERTIFICATE_INDEX.json`. The JSON lists profile arrays, not a
   proposition/obligation-to-script mapping.
3. `VALIDATION_STATUS.md` says the heavy scripts were audited previously rather
   than recording a complete single-command run for this exact package.
4. `n9_l5_exact.py` line 22 is an unconditional no-op assertion using
   `if False else True`.
5. `n9_l7_exact_structure.py` refers in its documentation to a round-1 progress
   file that is absent from the ZIP.

**Recommended fix:** either change the prose to match the package exactly, or
ship a top-level bundle containing the PDF, artifact directory, one exhaustive
manifest, and a proposition-level certificate index.

## 6. Manuscript corrections and clarifications

1. **Open stratum versus closed face.** Definition 2.1 defines `Sigma_Z` by
   `xi=0 iff i in Z`, but Lemma 2.3 then calls it the closed face and uses
   `xi=0 for i in Z`. Introduce separate notation, for example
   `F_Z={xi=0 for i in Z}` and `Sigma_Z=relint(F_Z)`.
2. **Uniform point notation.** On the normalised simplex, write
   `P((1/9)1)=9`, not `P(1)=9`, or explicitly invoke homogeneity.
3. **Nowosad–Yamagami terminology.** Define the algebraic set `[a]` used in the
   cited theorem rather than calling it merely the “closed subgroup generated
   by a.” The finite-dimensional argument that `a^t` belongs to it should be
   stated explicitly.
4. **Uniform Hessian provenance.** Equation (1) is plausible and independently
   consistent with the Fourier expansion, but the artifact script starts from
   the dangerous bracket rather than deriving the displayed Hessian formula.
   Add a short symbolic derivation/check.
5. **Interval rigor.** A few interval scripts construct endpoints through
   `mp.mpf` before `mpmath.iv`. The margins are large enough that this did not
   expose a numerical issue, but exact decimal strings or rational outward
   endpoints would better match the paper's formal-rigor claim.

## 7. What is already strong

The following parts are unusually thorough and survived the audit:

- exact enumeration of all nine dihedral support strata and child relations;
- exact L=3 and L=5 endpoint polynomials and Sturm isolation;
- exact L=7 resultant splitting into the genuine R and E components;
- reconstruction and root isolation of the degree-45 crossing polynomial;
- correction of the palindromic one-zero branch using an explicit boundary
  witness rather than an invalid saddle-only claim;
- exact reconstruction of the non-palindromic core and classification of the
  discarded closure factors;
- exact endpoint ordering and interval union;
- full-support Fourier/Hessian placement relative to the boundary band;
- clean PDF presentation and internally consistent numerical endpoint values.

## 8. Minimum revision needed for a full pass

A full pass requires all of the following:

1. add the exact no-reentry seam certificate;
2. replace the `(4,5)` script by the corrected Descartes/KKT version;
3. add the global E-window containment certificate;
4. add a self-contained builder and exact identity checker for `QN`, `QD`, and
   the Theta numerator;
5. update the runner, manifests, certificate index, and Section 9 claims;
6. make the small notation/prose corrections above;
7. rerun one exhaustive command from a fresh extraction and archive its full
   log.

After items 1–3, the theorem-level gaps I found are closed. Item 4 remains the
reason I cannot issue an unconditional correctness/reproducibility pass.
