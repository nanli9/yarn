#include "yarn/solvers/newton.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

// Newton's method: at each x, solve H d = -g for a step, shorten it until the
// energy drops, take it, repeat. Built from:
//
//   * a linear solver -- solvers/cholesky.hpp
//   * a LineSearch    -- BacktrackingLineSearch in solvers/line_search.hpp
//   * an Objective    -- the IncrementalPotential of a backward Euler step
//
// tests/sim_check.cpp runs it on a quadratic bowl, where the first full step
// lands on the minimum, and through BackwardEuler.

namespace yarn::solvers {

Newton::Newton(std::shared_ptr<CholeskySolver> linear, std::shared_ptr<LineSearch> search,
               NewtonOptions options)
    : linear_(std::move(linear)), search_(std::move(search)), options_(options) {
  if (!linear_) throw std::invalid_argument("yarn: Newton: linear solver is null");
  if (!search_) throw std::invalid_argument("yarn: Newton: line search is null");
}

std::string Newton::name() const { return "newton"; }

SolveResult Newton::solve(Objective& problem, VecX& x) const {
  const Index dofs = problem.dofs();
  if (x.size() != dofs) {
    throw std::invalid_argument("yarn: Newton: x has " + std::to_string(x.size()) +
                                " entries but the objective has " + std::to_string(dofs));
  }

  // Allocated once, outside the loop.
  VecX g = VecX::Zero(dofs);
  VecX d = VecX::Zero(dofs);

  Index i = 0;
  bool converged = false;
  bool analysed = false;
  SolveResult result;

  while (i < options_.maxIterations && !converged) {
    const double energy = problem.value(x);
    problem.gradient(x, g);

    result.iterations = i;
    result.finalEnergy = energy;
    result.finalGradientNorm = dofs > 0 ? g.cwiseAbs().maxCoeff() : 0.0;

    // Checked before the tolerance: a maximum cannot be trusted to report a
    // NaN, and a gradient with one in it could otherwise pass as converged.
    // Stopping here leaves x where it is instead of writing NaN into it.
    if (!std::isfinite(energy) || !g.allFinite()) break;

    // Tested before the first factorisation, so a state already at equilibrium
    // costs one gradient and nothing else.
    if (result.finalGradientNorm < options_.gradientTolerance) {
      converged = true;
      break;
    }

    const SparseMatrix& h = problem.hessian(x);

    // The symbolic analysis depends only on the sparsity pattern, so it is done
    // once and reused until the pattern changes.
    if (!analysed || problem.patternChanged()) {
      linear_->analyse(h);
      analysed = true;
    }

    // False means a zero pivot: the matrix is singular. An indefinite matrix is
    // not caught here; if its step points uphill the line search stops. Asking
    // the objective to project its Hessian is what prevents that.
    if (!linear_->factorise(h)) break;

    // The step is d = -H^-1 g. Solving with g and negating keeps g intact for
    // the line search, which needs it for the Armijo test.
    if (!linear_->solve(g, d)) break;
    d = -d;

    // The quadratic model is only local, so a full step can overshoot. Near the
    // solution t comes back as 1 and the quadratic convergence returns.
    const double t = search_->search(problem, x, d, energy, g);
    if (t == 0.0) {
      converged = !options_.failOnStalledLineSearch;
      break;
    }

    x += t * d;
    ++i;
    result.iterations = i;

    // A Newton step this short cannot improve x further. The test is on the
    // full step d, not the t * d taken: a line search that backtracked to a tiny
    // t far from the answer has barely moved x, and that is not convergence.
    // The energy and norm reported are the ones measured at the top of this
    // iteration.
    if (d.norm() < options_.stepTolerance) converged = true;
  }

  // On a break, x still holds the best iterate found and converged is false.
  result.converged = converged;
  return result;
}

}  // namespace yarn::solvers
