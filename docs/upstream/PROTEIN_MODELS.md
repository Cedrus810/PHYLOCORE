# Protein model audit

Reference: PHYLIP 3.697 `src/protdist.c` and `doc/protdist.html`.

## Models

- `protdist` defaults to JTT (Jones, Taylor, and Thornton 1992).
- The Dayhoff option is the DCMut/PAM parameterization, not the original PAM001
  matrix. PHYLIP cites `http://www.ebi.ac.uk/goldman-srv/dayhoff/`.
- Both models use precomputed 20-dimensional spectral decompositions. PHYLIP
  credits the JTT decomposition to Elisabeth Tillier.
- `fracchange` is 1.0 for both models, so the reported distance is the normalized
  branch length in expected-fraction-changed units.

## State order

The 20 model states are:

```text
A R N D C Q E G H I L K M F P S T W Y V
```

Ambiguity handling:

- `B` is the sum of `N` and `D` possibilities.
- `Z` is the sum of `Q` and `E` possibilities.
- `X`, `-`, `?`, and `*` are missing; a site is dropped only for the pair when
  either sequence has a missing state.
- PHYLIP rejects `J`, `O`, `U`, and `.` in protein input. PHYLOCORE keeps `.`
  accepted by its general alignment reader but treats it as missing for protein
  distances; `J/O/U` are rejected by the protein distance engine.

## Likelihood and optimization

For states `a` and `b`, PHYLIP evaluates:

```text
P_ab(t)  = sum_m U[m,a] U[m,b] exp(lambda_m t)
P'_ab(t) = sum_m lambda_m U[m,a] U[m,b] exp(lambda_m t)
P''_ab(t)= sum_m lambda_m^2 U[m,a] U[m,b] exp(lambda_m t)
```

For ambiguous states it sums these quantities over all allowed state pairs
before taking the logarithm. Pairwise log likelihood, slope, and curvature are
then accumulated over comparable sites.

PHYLIP starts at `t=0.1`, uses `delta=t/2`, performs 20 Newton/fallback steps,
and clamps finite distances to a minimum of `1e-5`. PHYLOCORE reproduces this
numerical contract for `jtt` and `pam` while keeping the implementation
independent.

## Licensing and provenance

The spectral values are numerical model parameters extracted from PHYLIP 3.697
`src/protdist.c`, which is BSD-2-Clause. They are stored in
`src/protein_models.cpp` with source comments. No PHYLIP likelihood or
optimization source code is copied into PHYLOCORE.

PHYLIP 3.697 copyright notice (for those extracted parameter values):

> Copyright (c) 1980-2014, Joseph Felsenstein. All rights reserved.
>
> Redistribution and use in source and binary forms, with or without
> modification, are permitted provided that the following conditions are met:
>
> 1. Redistributions of source code must retain the above copyright notice, this
>    list of conditions and the following disclaimer.
> 2. Redistributions in binary form must reproduce the above copyright notice,
>    this list of conditions and the following disclaimer in the documentation
>    and/or other materials provided with the distribution.
>
> THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
> AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
> IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
> DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
> FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
> DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
> SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
> CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
> OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
> OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
