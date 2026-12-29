#pragma once

// What an integrator holds when it needs an objective minimised, and does not
// care how. Newton is the only solver for now; another one (for example a
// block-local solver) implements the same interface and BackwardEuler never
// learns which it was given.

#include "yarn/core/types.hpp"
#include "yarn/solvers/objective.hpp"

#include <string>

namespace yarn::solvers {

/// How a solve ended.
struct SolveResult {
  bool converged = false;
  Index iterations = 0;
  double finalGradientNorm = 0.0;  ///< infinity norm
  double finalEnergy = 0.0;
};

class NonlinearSolver {
 public:
  virtual ~NonlinearSolver() = default;

  /// A short name, for logs.
  virtual std::string name() const = 0;

  /// Minimises `problem`, starting from `x` and overwriting it with the answer.
  /// On failure x still holds the best iterate found and `converged` is false;
  /// the caller decides whether that is good enough.
  virtual SolveResult solve(Objective& problem, VecX& x) const = 0;
};

}  // namespace yarn::solvers
