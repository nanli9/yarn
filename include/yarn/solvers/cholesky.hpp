#pragma once

// Sparse Cholesky (LDL^T) via Eigen's SimplicialLDLT: the linear solver Newton
// uses for each step H d = -g.
//
// analyse / factorise are split because the symbolic analysis depends only on
// the sparsity pattern: it is done once and reused across Newton iterations,
// until the pattern changes.
//
// Newton needs a positive-definite matrix, which is why energy terms project
// their Hessians. LDL^T does not check that: an indefinite matrix factorises
// without complaint, and only an exactly zero pivot fails. A skipped projection
// shows up, if at all, as Newton's line search stopping on an uphill step.

#include "yarn/core/types.hpp"

#include <memory>
#include <string>

namespace yarn::solvers {

/// Factorises a sparse symmetric matrix and solves with it. Keeps its own copy
/// of the matrix, so the caller may rebuild its own.
class CholeskySolver final {
 public:
  CholeskySolver();
  ~CholeskySolver();

  /// "cholesky".
  std::string name() const;

  /// Analyses the sparsity pattern. Throws std::runtime_error when the matrix
  /// is structurally singular.
  void analyse(const SparseMatrix& a);

  /// Numerical factorisation; runs analyse() first if it never ran. Returns
  /// false on an exactly zero pivot.
  bool factorise(const SparseMatrix& a);

  /// Solves a x = rhs with the current factorisation. `rhs` and `x` must both
  /// already have one entry per row of the matrix. Throws std::logic_error
  /// before a successful factorise(), and std::invalid_argument on a size
  /// mismatch.
  bool solve(const VecX& rhs, VecX& x) const;

 private:
  struct Implementation;
  std::unique_ptr<Implementation> impl_;
};

}  // namespace yarn::solvers
