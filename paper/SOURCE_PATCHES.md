# Source-level manuscript patches

The distributed PDF already contains these revisions. This note records the semantic source edits for integration into the author's LaTeX source.

## Proposition 7.3: replace the Hessian-sign portion before the upper-end paragraph

Use the source-level recurrence certificate `round3/n9_qdir_theta_builder_exact.py` as authoritative. State that it reconstructs `a_2,...,a_7`, `h_1,...,h_6`, and the displayed `W_{23},W_{24},W_{34}`; proves

\[
Q_{321/1250}<0
\quad\text{on}\quad
[0,0.17]\cup[0.19,0.361065];
\]

and proves

\[
\frac{d^2}{dA^2}\Theta(A,\sigma(A))
\in(-0.449572870,-0.057952821)<0
\quad\text{on}\quad[0.17,0.19],
\]

where

\[
\Theta=W_{23}W_{24}+W_{23}W_{34}+W_{24}W_{34}.
\]

Combine this with the exact local pitchfork coefficient

\[
\lim_{\xi\to0^+}\frac{\Theta}{\xi^2}
\in[-0.015569468899952584,-0.015569468899952357]
\]

to conclude that `Theta<0` throughout the collar.

## Proposition 7.3: no-reentry endpoint

After the original exact cover through `A=0.6476`, add that the unique core frontier satisfies

\[
r_{52}\in(0.6476,0.6477),
\]

and that `n9_a7_no_reentry_seam_exact.py` proves `N(A,0.99)>0` and negativity of the reconstructed `a_7` numerator on

\[
A\in[0.6476,0.6477],\qquad \sigma\in[0.99,1].
\]

## Section 9

Identify `round3/n9_qdir_theta_builder_exact.py` as the authoritative source-level Hessian certificate. The older `QN/QD` mean-envelope and common-numerator collar objects are retained as redundant cross-checks, not as premises of the proof. State that the package-root `SHA256SUMS.txt` covers the paper PDF and complete artifact tree, and that `CERTIFICATE_INDEX.json` maps obligations to scripts.
