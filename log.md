# Search and verification log — 2026-12-13

## Inputs and scope

Read the Problem 73 entry in `frontier15_full.json` and the #529 and #602
entries in `prior_accepted_details.json`. The latter file did not contain a
key for #288. The Problem 73 entry supplied its result, checker discussion
and verification summary; `live_issues.json` also listed #288 as accepted.
The numbers used for comparison were #288's stationary 3.531182739527…,
#529's split 18/5, and #602's upper witness 3.91541597175412. No prior
certificate, upper pulse, or numerical trajectory is an input to this proof.
The original task checker was not available locally. This is a standalone
mathematical verification, not an official checker result.

## Discovery method (not part of the trusted computation)

* Retain the spinors, scale the excited amplitudes rationally, and quotient
  the real monomial algebra by the three normalization equations. Use the
  sector-weight and drive-phase symmetries, retaining real parts of products.
* First solve stationary moment SDPs. Clarabel gave about 2.9402 at degree
  six and 3.2832 at degree eight with the bases tried here. A custom
  solver gave about 3.3755 at degree ten. These exploratory objectives are
  not claimed bounds and do not reproduce the bases of earlier authors.
* Use the midpoint reflection in `Proof.md`. In the split search, the
  time-varying terms have state degree at most six; a common stationary
  polynomial reaches degree eight. This keeps the drift, including the
  exposure times clock derivative, at degree at most eight. Linear
  constraints eliminate drift terms containing only one excited factor.
  The constant component at the first node is fixed by setting its storage
  average with respect to exposure-weighted product sphere measure to zero.
  The objective is twice the negative initial value.
* Use cubic Bernstein cells, 367 real storage basis elements, and 920
  reduced drift coordinates per Bernstein coefficient. Group the square
  basis by sector weight and adjacent drive charges. Solve the dual
  moment problems with a custom primal-dual predictor-corrector method
  using NumPy/SciPy, semidefinite scaling by SVD, and compiled Hessian
  assembly. Eliminate cell-local moments before solving for shared storage
  coefficients. This numerical process only suggests witnesses.
* Round the free storage parameters on a 10^-12 grid, reconstruct the
  rational linear constraints, and refine each numerical Gram matrix by
  congruence steps to reduce the polynomial residual. Round Cholesky
  factors to integer numerators over 10^12. Use exact rational arithmetic
  to charge **every** remaining coefficient to the cost using the
  additional SOS identity in `Proof.md`. Only the final rational check
  decides acceptance. The reported numerical optimizer objective is not
  used to set a tolerance or to decide the verdict.

## Successful intermediate checks

| Cells on first half | Full cells | Exact clock cap verified |
|---:|---:|---:|
| 3 | 6 | 181/50 |
| 5 | 10 | 37/10 |
| 7 | 14 | 15/4 |
| 10 | 20 | 377/100 |
| 14 | 28 | 379/100 |
| 18 | 36 | 19/5 |
| 16, graded | 32 | 381/100 |
| 20, graded | 40 | 191/50 |

The last two runs used shorter cells near zero, where the storage coefficients
varied most rapidly. The final witness came from iterate 26 at cap 3.82.
Its 61 shared polynomial nodes give 80 Bernstein coefficient tests on
the first half, each with 56 blocks. The largest charged residual multiplier
is at most 107/10000000000. The certified positive separation is reported
in `proof_verification_output.txt`.

Only the strongest final witness is distributed. The smaller witnesses
were replaced, not combined. No claim of optimality of these partitions
or of this family of certificates is made.

## Cross-checks

- Recomputed all Gram monomial reductions independently using the binomial
  expansion of each power of a ground modulus squared, rather than the
  checker's recursive single-pair removal. The rational coefficients agreed.
- Independently checked all 367 basis derivatives using multiplicities and
  the six rational field coefficients, and checked exposure multiplication.
  A separate numerical diagnostic compared these derivatives to centered
  differences of the original spinor evolution at five random states. This
  diagnostic is not part of the proof or required by the verifier.
- During development, altered a midpoint constant, a first-node population
  coefficient and a square factor in turn. They were rejected for midpoint
  parity, a linear excited-amplitude residual and insufficient separation.
  These are mathematical checks, not a file hash: a different valid witness
  with sufficiently small perturbations can also pass.
- Python optimization flags `-O` and `-OO` both gave nonzero exits.
