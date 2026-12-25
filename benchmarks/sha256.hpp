#pragma once

#include "phylocore/detail/sha256.hpp"

namespace phylocore_bench {

using Sha256 = phylocore::detail::Sha256;
inline bool sha256_self_test() { return phylocore::detail::sha256_self_test(); }

}  // namespace phylocore_bench
