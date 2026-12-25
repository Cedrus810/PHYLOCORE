#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace phylocore {

// Cholesky factor of the submatrix of a symmetric matrix selected by `indices`,
// with symmetric diagonal scaling. Columns that depend on earlier ones are dropped,
// so for a consistent semidefinite system solve() returns the solution in which
// the dropped unknowns are zero.
class SubmatrixCholesky {
 public:
  SubmatrixCholesky(const std::vector<double>& matrix,
                    std::size_t dimension,
                    std::vector<std::size_t> indices)
      : dimension_(dimension), indices_(std::move(indices)) {
    const std::size_t m = indices_.size();
    scale_.resize(m);
    for (std::size_t i = 0; i < m; ++i) {
      const double diagonal = matrix[indices_[i] * dimension + indices_[i]];
      scale_[i] = diagonal > 0.0 ? 1.0 / std::sqrt(diagonal) : 0.0;
    }
    upper_.resize(m * m);
    for (std::size_t i = 0; i < m; ++i) {
      const double* source = matrix.data() + indices_[i] * dimension;
      for (std::size_t j = i; j < m; ++j) {
        upper_[i * m + j] = source[indices_[j]] * scale_[i] * scale_[j];
      }
    }
    factor();
  }

  bool full_rank() const { return full_rank_; }

  // Solves on the selected indices; all other entries of the result are zero.
  std::vector<double> solve(const std::vector<double>& rhs) const {
    const std::size_t m = indices_.size();
    std::vector<double> y(m);
    for (std::size_t i = 0; i < m; ++i) y[i] = rhs[indices_[i]] * scale_[i];
    for (std::size_t i = 0; i < m; ++i) {
      const double* row = upper_.data() + i * m;
      y[i] = row[i] > 0.0 ? y[i] / row[i] : 0.0;
      for (std::size_t j = i + 1; j < m; ++j) y[j] -= row[j] * y[i];
    }
    for (std::size_t i = m; i-- > 0;) {
      const double* row = upper_.data() + i * m;
      if (!(row[i] > 0.0)) continue;
      for (std::size_t j = i + 1; j < m; ++j) y[i] -= row[j] * y[j];
      y[i] /= row[i];
    }
    std::vector<double> result(dimension_, 0.0);
    for (std::size_t i = 0; i < m; ++i) result[indices_[i]] = y[i] * scale_[i];
    return result;
  }

 private:
  // Blocked right-looking U^T U factorization; only contiguous row updates.
  void factor() {
    constexpr std::size_t block = 48;
    const std::size_t m = indices_.size();
    const double threshold = static_cast<double>(m) * std::numeric_limits<double>::epsilon();
    const auto eliminate = [&](std::size_t k, std::size_t i) {
      const double* source = upper_.data() + k * m;
      double* target = upper_.data() + i * m;
      const double factor = source[i];
      if (factor == 0.0) return;
      for (std::size_t j = i; j < m; ++j) target[j] -= factor * source[j];
    };
    for (std::size_t begin = 0; begin < m; begin += block) {
      const std::size_t end = std::min(begin + block, m);
      for (std::size_t k = begin; k < end; ++k) {
        double* row = upper_.data() + k * m;
        if (!(row[k] > threshold)) {
          std::fill(row + k, row + m, 0.0);
          full_rank_ = false;
          continue;
        }
        const double inverse = 1.0 / std::sqrt(row[k]);
        for (std::size_t j = k; j < m; ++j) row[j] *= inverse;
        for (std::size_t i = k + 1; i < end; ++i) eliminate(k, i);
      }
      for (std::size_t i = end; i < m; ++i) {
        for (std::size_t k = begin; k < end; ++k) eliminate(k, i);
      }
    }
  }

  std::size_t dimension_ = 0;
  std::vector<std::size_t> indices_;
  std::vector<double> scale_;
  std::vector<double> upper_;
  bool full_rank_ = true;
};

}  // namespace phylocore
