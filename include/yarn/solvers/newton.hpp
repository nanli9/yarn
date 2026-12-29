#pragma once

// Newton's method with a line search, on any Objective. BackwardEuler hands it
// an IncrementalPotential; each iteration it factorises the Hessian with
// CholeskySolver and asks a LineSearch how far to step.

#include "yarn/solvers/cholesky.hpp"
#include "yarn/solvers/line_search.hpp"
#include "yarn/solvers/nonlinear_solver.hpp"
#include "yarn/solvers/objective.hpp"

#include <memory>
#include <string>

namespace yarn::solvers {

/// Stopping rules for Newton.
struct NewtonOptions {
  /// Newton iterations before giving up with converged = false.
  Index maxIterations = 32;

  /// Converged when the gradient's infinity norm falls below this. An absolute
  /// tolerance on a force has units, so it has to be set per problem.
  double gradientTolerance = 1.0e-6;

  /// Converged when the full Newton step d = -H^-1 g, before the line search
  /// scales it, is shorter than this (2-norm).
  double stepTolerance = 1.0e-10;

  /// When the line search finds no decrease (t = 0), Newton stops. With this on
  /// it reports converged = false; off, the same stop is reported as converged,
  /// which is for debugging only.
  bool failOnStalledLineSearch = true;
};

/// Minimises an objective, starting from `x` and overwriting it with the answer.
///
/// The linear solver and the line search are injected rather than chosen here,
/// so swapping the line search changes a call site instead of this file.
class Newton final : public NonlinearSolver {
 public:
  /// Throws std::invalid_argument on a null linear solver or line search.
  Newton(std::shared_ptr<CholeskySolver> linear, std::shared_ptr<LineSearch> search,
         NewtonOptions options = {});

  /// "newton".
  std::string name() const override;

  /// Converged when the gradient's infinity norm is below gradientTolerance, or
  /// the full Newton step is shorter than stepTolerance. Stops unconverged on a
  /// non-finite energy or gradient, a zero pivot, a stalled line search or
  /// maxIterations. Throws std::invalid_argument when x does not have
  /// problem.dofs() entries.
  SolveResult solve(Objective& problem, VecX& x) const override;

 private:
  std::shared_ptr<CholeskySolver> linear_;
  std::shared_ptr<LineSearch> search_;
  NewtonOptions options_;
};

}  // namespace yarn::solvers
