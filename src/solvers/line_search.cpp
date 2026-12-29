#include "yarn/solvers/line_search.hpp"

#include <stdexcept>

// Backtracking on the Armijo condition:
//
//     f(x + t d)  <=  f(x)  +  c t (g . d)
//
// g . d is the slope of the energy along d at t = 0, so t (g . d) is the drop
// the linear model promises for a step of t. Accept t once the real drop is at
// least a fraction c of the promised one.
//
// For a smooth f with g . d < 0, a small enough t always satisfies the
// condition. An uphill d is rejected before the first trial, so returning 0
// after maxSteps trials means none of them passed.

namespace yarn::solvers {

BacktrackingLineSearch::BacktrackingLineSearch(double armijo, double shrink, Index maxSteps)
    : armijo_(armijo), shrink_(shrink), maxSteps_(maxSteps) {
  if (!(armijo > 0 && armijo < 1)) {
    throw std::invalid_argument("yarn: BacktrackingLineSearch: armijo must be in (0, 1)");
  }
  if (!(shrink > 0 && shrink < 1)) {
    throw std::invalid_argument("yarn: BacktrackingLineSearch: shrink must be in (0, 1)");
  }
  if (maxSteps <= 0) {
    throw std::invalid_argument("yarn: BacktrackingLineSearch: maxSteps must be positive");
  }
}

std::string BacktrackingLineSearch::name() const { return "backtracking"; }

// Start at the full Newton step. Near the solution it is accepted first try,
// which is what keeps Newton's quadratic convergence.
double BacktrackingLineSearch::search(const Objective& problem, const VecX& x,
                                      const VecX& direction, double energy,
                                      const VecX& gradient) const {
  // Checked once, up front. A non-negative slope means d points uphill, and no
  // t can fix that: almost always an unprojected Hessian or a sign error in the
  // gradient.
  const double slope = gradient.dot(direction);
  if (!(slope < 0)) return 0.0;

  // x belongs to the solver, and a rejected trial must not disturb it. One
  // vector per search() call, reused across every trial.
  VecX candidate(x.size());

  double t = 1.0;
  for (Index step = 0; step < maxSteps_; ++step) {
    candidate = x + t * direction;

    // One full energy evaluation per trial: the cost of a line search.
    if (problem.value(candidate) <= energy + armijo_ * t * slope) return t;

    t *= shrink_;
  }
  return 0.0;
}

}  // namespace yarn::solvers
