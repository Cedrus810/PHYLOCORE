# PHYLOCORE

**A C++20 core for classical phylogenetic analysis.**

PHYLOCORE provides deterministic, testable implementations of distance
estimation, distance-based tree construction, branch fitting, topology search,
bootstrap resampling, consensus, and tree-ensemble metrics. It is designed as a
CPU-only numerical library and command-line tool, with PHYLIP 3.697 as an
independent differential reference.

> **Project status:** 0.2.0 candidate. The CPU correctness slice is implemented
> and validated, but PHYLOCORE is not yet a complete replacement for PHYLIP.
> CUDA/SIMD backends, clock constraints, and continuous-trait models are future
> work.

## Why PHYLOCORE?

- **One coherent API.** A single public header, `phylocore/phylocore.hpp`, exposes
  the complete C++ interface.
- **Reproducible results.** Deterministic tree construction, canonical split
  handling, documented tie-breaking, and checksum-aware benchmarks.
- **Classical methods, modern engineering.** NJ, BIONJ, dynamic NJ, UPGMA,
  active-set NNLS, LSQR, NNI, and SPR in a modular C++20 codebase.
- **Validated against PHYLIP.** Automated differential checks cover distance
  models, NJ/UPGMA path lengths, and fixed-topology Fitch–Margoliash fitting.
- **Practical workflows.** FASTA/PHYLIP input, Newick I/O, streaming bootstrap,
  consensus, split support, RF metrics, and static release packaging.
- **No runtime dependencies.** The default CLI is statically linked and does not
  require a scripting language or third-party runtime.

## Documentation

| Document | Purpose |
|---|---|
| [Research status](docs/RESEARCH_STATUS.md) | Implemented scope, validation evidence, limitations, and risks |
| [C++ API](docs/API.md) | Ownership, errors, labels, missing data, and numerical semantics |
| [Release notes](docs/RELEASE_NOTES.md) | 0.2.0 changes, compatibility notes, and known limitations |
| [Execution plan](docs/EXECUTION_PLAN.md) | Dependency-ordered development and research roadmap |
| [Next steps](docs/NEXT_STEPS.md) | Prioritized engineering and algorithm work |
| [Benchmark guide](docs/validation/BENCHMARKS.md) | Benchmark suites, reproducibility, and output semantics |
| [NNI search](docs/validation/NNI.md) | Exact and incremental nearest-neighbor interchange search |
| [SPR search](docs/validation/SPR.md) | Exact and incremental subtree prune-and-regraft search |
| [Project design](PHYLOCORE_Project_Design.md) | Original architecture and long-term algorithm roadmap |
| [Documentation index](docs/README.md) | Full navigation and recommended reading order |

## Implemented functionality

| Area | Current support |
|---|---|
| Data model | `TaxonTable`, `Alignment`, `SitePatternTable`, packed `DistanceMatrix`, `Tree` |
| Input/output | FASTA, sequential/interleaved PHYLIP, Newick with quoted labels, PHYLIP distance matrices |
| DNA/RNA distances | p, JC69, K80, PHYLIP-compatible Kimura, F84, TN93, LogDet |
| Protein distances | JTT and DCMut/Dayhoff PAM |
| Tree construction | Canonical NJ, exact dynamic NJ, BIONJ, weighted-cluster UPGMA |
| Resampling | IID site bootstrap over compressed patterns with independent replicate streams |
| Tree ensembles | Split extraction, streaming accumulator, strict/majority consensus, split support |
| Tree metrics | RF, normalized RF, weighted RF, B×B distance matrices, `treedist` CLI |
| Branch fitting | Fixed-topology LS/WLS, sparse observations, LSQR, active-set NNLS, KKT diagnostics |
| Topology search | Exact/incremental NNI and exact/incremental SPR with pruning and exact fallback |
| Differentiation | `FitSensitivity` for branch-length JVP/VJP with respect to distances |
| Engineering | Unified C++ header, version reporting, static library/header installation, CI, benchmarks |

## Build and test

Requirements: a C++20 compiler, CMake 3.20 or newer, and Make or Ninja.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPHYLOCORE_STATIC_LINK=ON
cmake --build build -j2
ctest --test-dir build --output-on-failure
```

Verify the default static CLI:

```bash
file build/phylocore
ldd build/phylocore   # expected: "not a dynamic executable"
./build/phylocore --version
```

`ldd` returns a non-zero status for a static executable; this is expected.

## Command-line tour

```bash
# Estimate pairwise distances
./build/phylocore distance aligned.fasta --model k80 --output distances.txt

# Build trees
./build/phylocore build distances.txt --method nj --output tree.nwk
./build/phylocore build distances.txt --method dynamic-nj --output dynamic-nj.nwk
./build/phylocore build distances.txt --method bionj --output bionj.nwk
./build/phylocore build distances.txt --method upgma --output upgma.nwk

# Fit branch lengths on a fixed topology
./build/phylocore fit tree.nwk --distances distances.txt \
  --objective fitch-margoliash --power 2 --nonnegative --output fitted.nwk

# Search topology with NNI or SPR
./build/phylocore fit tree.nwk --distances distances.txt --search nni --output nni.nwk
./build/phylocore fit tree.nwk --distances distances.txt --search spr --output spr.nwk

# Bootstrap, consensus, and support export
./build/phylocore bootstrap aligned.fasta --model phylip-k80 --method nj \
  --replicates 1000 --seed 42 --output-dir result
./build/phylocore consensus result/trees.nwk --method majority \
  --output result/consensus.nwk --support-output result/support.tsv

# Compare trees in an ensemble
./build/phylocore treedist result/trees.nwk --metric rf --output result/rf.txt
./build/phylocore treedist result/trees.nwk --metric weighted-rf --normalized \
  --output result/weighted-rf-normalized.txt
```

Bootstrap writes `trees.nwk`, `consensus.nwk`, `support.tsv`, and `metadata.json`
to the requested output directory.

### Distance model names

| Name | Meaning |
|---|---|
| `p` | p-distance / Hamming distance |
| `jc69` | Jukes–Cantor closed form |
| `k80` | Classic Kimura 2-parameter closed form |
| `phylip-k80` | PHYLIP 3.697 Kimura mode with fixed transition/transversion ratio 2 |
| `f84` | F84 numerical distance with empirical base frequencies and fixed ti/tv 2 |
| `tn93` | TN93 numerical distance with empirical frequencies and per-pair κ1/κ2 estimation |
| `logdet` | LogDet distance from the 4×4 pairwise substitution-count matrix |
| `jtt` | JTT protein distance with PHYLIP-compatible spectral parameters |
| `pam` | DCMut/Dayhoff PAM protein distance with PHYLIP-compatible spectral parameters |

`phylip-k80` exists because PHYLIP's numerical likelihood estimate is not
identical to the classic K80 closed-form estimator. `tn93` fixes empirical base
frequencies from the alignment and estimates two transition/transversion ratios
plus a normalized branch length for each pair.

## Current semantics

- DNA/RNA input is uppercased; `U` maps to `T` under both `dna` and `rna`.
- Protein input supports the 20 standard amino acids, `B=N/D`, and `Z=Q/E`.
  `X`, `-`, `?`, `*`, and `.` are missing for protein distances; `J/O/U` are
  rejected by the JTT/PAM engine.
- Only unambiguous `A/C/G/T` states contribute to DNA pairwise counts.
- Missing or ambiguous states use pairwise deletion. `.` is missing, not
  "same as the first sequence"; PHYLIP rejects it.
- Distance matrices must be symmetric within `1e-9`, matching PHYLIP. A `nan`
  entry is a missing distance: `fit` skips it, while tree building rejects it.
- Bootstrap replicates with undefined distances count as failed and do not stop
  the run.
- Newick output keeps 10 decimal places.
- A pair with no comparable sites produces `NaN`; saturated model distances
  produce infinity. The CLI rejects non-finite matrices before tree building.
- LogDet uses pairwise deletion for ambiguous states. Zero row/column frequencies
  or a non-positive determinant produce infinity.
- NJ tie-breaking follows active-node order and is deterministic.
- Negative NJ branch lengths are allowed, matching PHYLIP's default behavior.
- Bootstrap uses `std::mt19937_64`; results are reproducible on the same
  standard-library implementation.
- Branch fitting treats `NaN` distances as missing and rejects infinities.
  Non-negative branch lengths are the default; use `--allow-negative` for
  unconstrained LSQR.

## C++ API

Include the unified public header:

```cpp
#include <phylocore/phylocore.hpp>

int main() {
  auto taxa = phylocore::TaxonTable::from_labels({"a", "b", "c", "d"});
  return taxa.size() == 4 ? 0 : 1;
}
```

Link against the installed static library:

```bash
c++ -std=c++20 -I/path/to/include example.cpp \
  -L/path/to/lib -lphylocore_core -o example
```

See [docs/API.md](docs/API.md) for ownership, exception behavior, label order,
missing values, numerical tolerances, `FitSensitivity`, and NNI/SPR search
semantics. Buildable examples are in [examples/](examples/).

## Benchmarks

Benchmarks are optional and do not change the default CLI build:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DPHYLOCORE_BUILD_BENCHMARKS=ON
cmake --build build --target phylocore_benchmark -j2
./build/phylocore_benchmark --quick --repeats 1 \
  --output build/benchmark-quick.json --csv build/benchmark-quick.csv
```

The benchmark subsystem uses deterministic synthetic data and records input and
result SHA256 hashes, dataset dimensions, model settings, build configuration,
wall-clock time, throughput, and peak RSS. See the
[benchmark guide](docs/validation/BENCHMARKS.md) for suite contents and
reproducibility rules.

Performance numbers in the documentation are exploratory single-machine
measurements, not cross-machine guarantees.

## Static release package

Build the versioned release archive:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPHYLOCORE_STATIC_LINK=ON
cmake --build build --target release -j2
```

Artifacts are written to `build/dist/`:

```text
phylocore-0.2.0-linux-x86_64.tar.gz
phylocore-0.2.0-linux-x86_64.tar.gz.sha256
```

Verify and install the package:

```bash
tar -xzf build/dist/phylocore-0.2.0-linux-x86_64.tar.gz
cd phylocore-0.2.0-linux-x86_64
./verify.sh
./install.sh /usr/local
```

`install.sh` also accepts `DESTDIR` for staged installs. Remove the installation
with:

```bash
./uninstall.sh /usr/local
```

## PHYLIP reference environment

The upstream archive, build manifest, and reference executables are documented in
[docs/upstream/UPSTREAM_MANIFEST.md](docs/upstream/UPSTREAM_MANIFEST.md). To run
the differential check:

```bash
./build/phylocore_differential ./build/phylocore ./upstream/exe
```

The check compares F84, JC69, PHYLIP-compatible Kimura, LogDet, JTT, and PAM
matrices; NJ and UPGMA pairwise path lengths; and fixed-topology Fitch–Margoliash
fits against PHYLIP 3.697. TN93 is validated separately against expected counts
from an independent uniformization implementation.

## Project status and roadmap

The 0.2.0 candidate includes the CPU correctness slice, streaming bootstrap and
consensus support, tree-ensemble metrics, fixed-topology fitting and
differentiation, NNI/SPR search, BIONJ, dynamic NJ, benchmarks, CI, and static
release packaging.

Remaining work includes:

- Real-data benchmarks and strong comparisons with FastME, DecentTree/anjl, and
  TreeDist/tqDist.
- Further Dynamic NJ tuning on real matrices.
- Streaming input for the standalone `consensus` CLI.
- SIMD and CUDA backends, clock constraints, and continuous-trait models.

See [docs/EXECUTION_PLAN.md](docs/EXECUTION_PLAN.md) for the dependency-ordered
roadmap and [docs/RESEARCH_STATUS.md](docs/RESEARCH_STATUS.md) for current
validation evidence and limitations.

## Acknowledgements

The development of PHYLOCORE used large language models made available through
[StepThesis](https://platform.stepfun.com/stepthesis) (阶跃科研助力计划), the
research support program of [StepFun](https://www.stepfun.com/) (阶跃星辰).

## License

PHYLOCORE is distributed under the [MIT License](LICENSE).
Precomputed JTT and DCMut/PAM spectral parameters in `src/protein_models.cpp`
originate from PHYLIP 3.697 (BSD-2-Clause); see
[docs/upstream/PROTEIN_MODELS.md](docs/upstream/PROTEIN_MODELS.md) for
provenance and notice details.
