#pragma once

// Choosing how far to move along a descent direction. Newton calls one per
// iteration with its Newton step d; a line search reads only the objective's
// value(), and returns the step length t to take along d.

#include "yarn/solvers/objective.hpp"

#include <string>

namespace yarn::solvers {

/// The interface Newton holds.
class LineSearch {
 public:
  virtual ~LineSearch() = default;

  /// A short name, for logs.
  virtual std::string name() const = 0;

  /// Returns the step length to take from `x` along `direction`, or 0 when no
  /// acceptable step was found. `energy` and `gradient` are the values already
  /// computed at `x`, passed in so the search does not recompute them.
  virtual double search(const Objective& problem, const VecX& x, const VecX& direction,
                        double energy, const VecX& gradient) const = 0;
};

/// Starts at t = 1 and multiplies t by `shrink` until the Armijo
/// sufficient-decrease condition holds, trying at most `maxSteps` values.
class BacktrackingLineSearch final : public LineSearch {
 public:
  /// Throws std::invalid_argument unless armijo and shrink are in (0, 1) and
  /// maxSteps is positive.
  explicit BacktrackingLineSearch(double armijo = 1.0e-4, double shrink = 0.5,
                                  Index maxSteps = 32);

  std::string name() const override;
  double search(const Objective& problem, const VecX& x, const VecX& direction, double energy,
                const VecX& gradient) const override;

 private:
  double armijo_;
  double shrink_;
  Index maxSteps_;
};

}  // namespace yarn::solvers
