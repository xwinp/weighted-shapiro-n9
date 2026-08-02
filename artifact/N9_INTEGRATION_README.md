# n=9 integrated certificate artifact - audited revision

## Revision closure (August 2, 2026)

This revision closes all four findings in `docs/n9_full_audit_report.md`.

- **A / no-reentry seam:** `round3/n9_a7_no_reentry_seam_exact.py` covers `[0.6476,0.6477]`.
- **B / Hessian provenance:** `round3/n9_qdir_theta_builder_exact.py` reconstructs the KKT recurrence and `W23,W24,W34` directly and proves the load-bearing `Q_(321/1250)` and `Theta` signs with 384-bit dyadic outward-rounded Taylor models. The stored `QN/QD/Theta` tables are now redundant cross-checks, not axioms. Near the upper endpoint the builder uses the exact identities
`h5*h6=sigma*a6^2*(1-a6)` and `a7=(1-a6)+h6` to replace every apparent `0/0` ratio by an endpoint-regular rational expression.
- **C / (4,5) branch:** `n9_multigap_45_exact.py` uses Descartes' rule and exact KKT remainders; the false global derivative claim is removed.
- **D / E-component window:** `n9_l7_e_window_complete.py` gives the global Sturm window exhaustion.

The exact obligation-to-script map is `CERTIFICATE_INDEX.json`. Run the complete chain with:

```bash
python run_n9_integration.py --profile full
```

The full run executes 30 scripts and writes no proof conclusion from an unchecked floating-point sample.

---

# n=9 integrated classification audit

## Claimed theorem

For

\[
P_{9,p}(x)=\sum_{i=0}^{8}\frac{x_i}{p x_{i+1}+(1-p)x_{i+2}},
\qquad 0<p<1,
\]

let

\[
H_9=\{p\in(0,1):P_{9,p}(x)\ge 9\text{ for every admissible }x\}.
\]

The integrated certificate chain proves

\[
\boxed{H_9=(0,a_9]\cup[b_9,1)},
\]

where

\[
a_9=0.0708264058366074\ldots,
\qquad
b_9=0.433885882033698\ldots.
\]

Here `a9` is the lower positive crossing of the L=5 polynomial `Phi_19`
under `p=r/(1+r)`, and `b9` is the upper positive crossing of the L=7
polynomial `Psi_45` under the same change of variables.

Exact isolating brackets used by the integration layer are

```
a9 in (18066067/255075304, 14134829/199570045)
b9 in (0.433885882033628, 0.433885882033949)
```

## 1. Exact support-orbit graph

`n9_support_orbits_exact.py` enumerates all independent zero sets of `C9`
modulo the dihedral group.  Including the full-support stratum there are nine
orbits:

| zero-gap word | role | children |
|---|---|---|
| full | full support | `(9)` |
| `(9)` | one-zero L=9 | `(2,7),(3,6),(4,5)` |
| `(2,7)` | L=7 | `(2,2,5),(2,3,4)` |
| `(3,6)` | two-gap | `(2,3,4),(3,3,3)` |
| `(4,5)` | two-gap | `(2,2,5),(2,3,4)` |
| `(2,2,5)` | L=5 | `(2,2,2,3)` |
| `(2,3,4)` | three-gap | `(2,2,2,3)` |
| `(3,3,3)` | terminal | none |
| `(2,2,2,3)` | terminal L=3 | none |

Boundary inheritance therefore reduces the theorem to the interior KKT
certificates listed below and this finite directed graph.

## 2. Terminal and multi-gap faces

### `(2,2,2,3)` — L=3

`n9_l3_exact.py` proves

\[
P\ge5(pq^4)^{-1/5},
\]

with equality, and hence failure exactly on

\[
I_3=(a_3,b_3),
\]

where

```
a3 = 0.0710745287129610...
b3 = 0.3949893443229211...
```

### `(3,3,3)`

`n9_multigap_333_exact.py` gives

\[
P\ge 6/\sqrt{pq}\ge12>9.
\]

### `(2,3,4)`

`n9_multigap_234_exact.py` finds the unique possible positive interior KKT
point and proves its value is strictly above 9.  Thus this face can fail only
through its L=3 boundary, i.e. on `I3`.

### `(3,6)`

`n9_multigap_36_exact.py` gives a complete positive KKT parameterisation by
`z>1`, proves uniqueness, and proves `Pstat>9`.  Its boundary failure set is
therefore again `I3`.

### `(4,5)`

`n9_multigap_45_exact.py` gives the unique admissible interior branch and
proves its value is always above 9.  Its boundary failure set is `I5`, inherited
from `(2,2,5)`.

## 3. L=5 face `(2,2,5)`

`n9_l5_exact.py` reduces every positive KKT point to

\[
a^9=y(y^2-1),\qquad (y^2-1)^5=r^9y^4,
\]

proves the positive branch is unique, and derives the crossing polynomial
`Phi_19(r)`.  The stationary value is below 9 exactly on

\[
I_5=(a_5,b_5),
\]

with

```
a5 = 0.0708264058366074...
b5 = 0.4272171138810961...
```

The L=3 interval is strictly contained in `I5`.

## 4. L=7 face `(2,7)`

The exact stationary resultant has two components:

\[
\operatorname{Res}_b(n_D,n_E)
=-r^{105}u^{110}E(r,u)^2R(r,u).
\]

### R component

- `n9_l7_exact_structure.py` reconstructs the degree-45 crossing polynomial
  `Psi_45`, proves it squarefree and irreducible mod 11, and isolates its two
  positive roots.
- `n9_l7_R_branch_exact.py` uses the quartic invariant curve `Q(Z,Y)=0` to
  prove there is exactly one positive R lift for every `r>0`, that it is smooth,
  and that all recovered coordinates are positive.
- `n9_l7_R_sign_exact.py` proves the exact identity
  `u(Pstat-9)=C9` and fixes the `+,-,+` sign portrait by three rational interval
  samples.

Thus the R component is below 9 exactly on

\[
I_7=(a_7,b_7),
\]

where

```
a7 = 0.071064908963... 
b7 = 0.433885882033698...
```

### E component

`n9_l7_e_saddle.py` proves a middle `4x4` logarithmic-Hessian principal minor
is strictly negative on the complete positive E window.  Every E lift is a
saddle and cannot supply the face infimum.

The L=7 face failure set is therefore `I5 union I7` after boundary inheritance.

## 5. One-zero L=9 face `(9)`

### Palindromic branch

`n9_l9_pal_exact.py` corrects an older overstatement.  It is **not** true that
every palindromic point with value below 9 is a saddle.  The exact argument is:

1. below the unique antisymmetric-block degeneracy `C_H`, the branch is a
   saddle;
2. on the narrow interval from `C_H` to `C=0.577`, the palindromic value is
   above 8.99, while an explicit rational L=7 boundary witness is below 8.99
   for the corresponding `0.431<p<0.432`;
3. for `C>=0.577`, exact no-crossing resultants and one sample prove the
   palindromic value is above 9.

Hence the palindromic branch never lowers the one-zero face infimum.

### Non-palindromic branch

The independently audited round-3 chain in `round3/` proves:

- exact self-contained `G,S` reconstruction;
- a unique admissible pitchfork root;
- a single simple core root `sigma(A)` over the entire possible admissible
  range, excluding hidden branches or loops;
- source-level reconstruction of the recurrence and `W23,W24,W34`;
- a direct fixed negative Hessian direction on
  `[0,0.17] union [0.19,0.361065]`, proved with exact 384-bit dyadic
  outward-rounded Taylor models;
- direct strict concavity of `Theta` on the enlarged pitchfork collar
  `[0.17,0.19]`, combined with the exact local pitchfork coefficient;
- a negative upper endpoint Hessian limit and a nonzero regularised Jacobian;
- no admissible re-entry after `D_infty`: the original exact cover reaches
  `A=0.6476` and the homographic seam certificate reaches `A=0.6477`, past
  the final core frontier `r_52`.

Thus every non-palindromic interior stationary point is a saddle, and the
one-zero face infimum is inherited from `(2,7),(3,6),(4,5)`.

Its failure set is therefore

\[
I_5\cup I_7.
\]

## 6. Exact endpoint integration

`n9_endpoint_order_exact.py` and `n9_integration_logic.py` prove

\[
a_5<a_7<a_3<b_3<b_5<b_7.
\]

Consequently

\[
I_3\subset I_5,
\qquad
I_5\cup I_7=(a_5,b_7).
\]

Every parameter in `(a5,b7)` therefore has an explicit boundary face with
value below 9, and every viable boundary face is at least 9 outside this
interval.

## 7. Full support

`n9_s0_uniform_exact.py` computes the dangerous uniform-Hessian eliminant and
proves every Fourier Hessian mode is positive outside `(a5,b7)`.  The same
finite-dimensional Nowosad–Yamagami interior-uniqueness lemma used in the
n=5,7 paper then shows that the uniform ray is the unique full-support
interior local-minimum ray there, with value 9.

Combining this with the boundary recursion gives

\[
H_9=(0,a_5]\cup[b_7,1).
\]

Inside `(a5,b7)` a boundary witness already has value below 9, so no
full-support interior classification is needed there.

## 8. Script profiles

Run from this directory:

```bash
python run_n9_integration.py --profile quick
python run_n9_integration.py --profile reconstruct
python run_n9_integration.py --profile heavy
python run_n9_integration.py --profile full
```

- `quick`: low-degree exact certificates, cached high-degree consistency,
  lightweight round-3 certificates, and final logic.
- `reconstruct`: high-degree L=7 resultant reconstruction, palindromic L=9
  resultants, and exact endpoint integration.
- `heavy`: the three long centered-envelope/collar/no-reentry jobs.
- `full`: all profiles.

High-degree SymPy resultant/factorisation runtimes can vary substantially
between otherwise identical runs.  For auditability each script is a separate
subprocess and can be rerun independently.

## 9. Important corrections discovered during integration

1. The L=7 elimination has an E component in addition to the old R component.
   It is now excluded by an exact saddle certificate.
2. The old `(2,3,4)` and `(4,5)` narratives saying “no stationary point” were
   too strong.  Positive stationary points exist, but their values are above 9.
3. An early integration draft accidentally attached the L=7 quartic
   parameterisation to the `(3,6)` face.  The modules are now separated and
   each has its own exact parameterisation.
4. The palindromic L=9 branch contains a tiny below-9 local-minimum segment.
   It is excluded globally by comparison with an explicit lower L=7 boundary
   witness, not by a false saddle-only claim.

These corrections do not change the endpoint candidate; they are necessary
for a complete proof.
