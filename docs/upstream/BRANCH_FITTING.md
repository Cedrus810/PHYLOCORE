# Fixed-topology branch-fitting audit

Reference: PHYLIP 3.697 `src/fitch.c`, `src/kitsch.c`, and `doc/fitch.html`.

## Fitch-Margoliash objective

For a fixed topology, PHYLIP's Fitch criterion is:

```text
SSQ = sum_{i<j} w_ij (D_ij - d_T(i,j; l))^2
w_ij = 1 / D_ij^power
```

The default `power` is 2. PHYLIP clamps observed distances below `1e-6` to
`1e-6` before computing weights, which avoids a zero-distance singularity while
keeping the behavior deterministic. Negative branch lengths are disallowed by
default in `fitch`.

PHYLIP optimizes branch lengths with local tree traversals and smoothing. The
mathematical target for a fixed topology is the weighted least-squares optimum;
PHYLOCORE solves that target directly with matrix-free operators, so individual
branch lengths can differ slightly while the objective and KKT conditions are
checked directly.

## Kitsch / clock constraint

`kitsch` assumes contemporaneous tips and fits node heights/times rather than
independent unrooted branch lengths. This is a separate constrained problem. It
is not part of the first fixed-topology LS/WLS/NNLS slice.

## PHYLOCORE semantics for the first slice

- `least-squares`: `w_ij = 1`.
- `fitch-margoliash`: `w_ij = 1 / max(D_ij, 1e-6)^power`, default `power=2`.
- `NaN` distance entries are treated as missing observations and skipped.
- Infinite distances are rejected.
- Unconstrained LS uses matrix-free LSQR.
- Non-negative LS uses an active-set solver (block principal pivoting with
  Murty's rule as backup). Branches that the observations do not identify keep
  their input length. Projected accelerated gradient remains as a fallback for
  underdetermined problems that need more than 3p active-set updates.
- A rooted Newick tree with a degree-2 root has one unidentifiable split of its
  two root edges. PHYLOCORE excludes one root edge during optimization and
  redistributes the fitted sum across both root edges afterward, preserving all
  pairwise path lengths.

## Validation

Implemented and passing:

- Explicit small path-length oracle.
- Forward/adjoint inner-product identity and `A^T A` HVP identity, including trees
  with a degree-2 root.
- Noisy (non-additive) distances: the unconstrained LS and Fitch-Margoliash fits are
  stationary and no worse than the non-negative fits.
- Exact recovery of additive tree distances with LSQR and NNLS.
- Label reordering and one missing (`NaN`) observation.
- NNLS active-constraint KKT test.
- NNLS objective against exhaustive enumeration of all active sets on 6 taxa,
  including duplicate taxa (zero distances) and mismatched topologies.
- Missing distances (10-80%), where some branches are usually not identifiable:
  the KKT residual reaches rounding level.
- `normal_matrix` against `A^T W A` built column by column.
- `FitSensitivity` JVP against finite differences of `fit_branches`, and VJP
  against the JVP by inner products.
- Newick round-trip after fitting.

PHYLIP fitch differential result on the 4-taxon F84 sample:

```text
FITCH: max_path_delta=6.9e-05
FITCH: normalized_ssq_delta=2e-06
```

PHYLIP reports twice PHYLOCORE's `sum_squares` because its traversal visits both
directions of each symmetric pair. The differential check compares PHYLIP SSQ
against `2 * PHYLOCORE.sum_squares`.
