#include "yarn/solvers/cholesky.hpp"

#include <Eigen/SparseCholesky>

#include <stdexcept>
#include <string>

// Eigen does the factorisation. What lives here is the adapter: copy the matrix
// into one we own, hand it to SimplicialLDLT, and map analyse / factorise /
// solve onto its three phases (analyzePattern, factorize, solve).
//
// LDL^T rather than LL^T: no square roots, so it stays well behaved on a matrix
// that is only just positive definite.

namespace yarn::solvers {

struct CholeskySolver::Implementation {
  SparseMatrix matrix;  // a copy: the caller may rebuild its own
  Eigen::SimplicialLDLT<SparseMatrix> factorisation;
  bool analysed = false;
  bool factorised = false;
};

CholeskySolver::CholeskySolver() : impl_(std::make_unique<Implementation>()) {}

CholeskySolver::~CholeskySolver() = default;

std::string CholeskySolver::name() const { return "cholesky"; }

void CholeskySolver::analyse(const SparseMatrix& a) {
  impl_->matrix = a;

  impl_->factorisation.analyzePattern(impl_->matrix);
  if (impl_->factorisation.info() != Eigen::Success) {
    throw std::runtime_error("yarn: cholesky: analyzePattern failed; the matrix is "
                             "structurally singular, which usually means a row of the "
                             "Hessian is empty");
  }

  impl_->analysed = true;
  impl_->factorised = false;
}

bool CholeskySolver::factorise(const SparseMatrix& a) {
  if (!impl_->analysed) {
    // Makes a forgotten analyse() a slow path rather than a wrong answer.
    analyse(a);
  } else {
    impl_->matrix = a;
  }

  impl_->factorisation.factorize(impl_->matrix);
  impl_->factorised = impl_->factorisation.info() == Eigen::Success;

  // False rather than throwing: Newton decides what to do with a singular matrix.
  return impl_->factorised;
}

bool CholeskySolver::solve(const VecX& rhs, VecX& x) const {
  if (!impl_->factorised) {
    throw std::logic_error("yarn: cholesky: solve() before a successful factorise()");
  }
  if (rhs.size() != x.size() || rhs.size() != impl_->matrix.rows()) {
    throw std::invalid_argument("yarn: cholesky: rhs and x must both have " +
                                std::to_string(impl_->matrix.rows()) + " entries");
  }

  x = impl_->factorisation.solve(rhs);
  return impl_->factorisation.info() == Eigen::Success;
}

}  // namespace yarn::solvers
