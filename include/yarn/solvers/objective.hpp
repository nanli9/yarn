#pragma once

// The interface between a problem and a solver: a scalar function to minimise.
// IncrementalPotential (integrators/) implements it; Newton and the line search
// consume it.
//
// This is deliberately not a yarn interface, or even a physics interface. It is
// "a function from a vector to a number, with derivatives". The solvers are
// written against this and nothing else: no spline, no energies, no time step.
//
// The test that the boundary has held: no header under solvers/ may include
// anything from models/, energies/ or integrators/.

#include "yarn/core/types.hpp"

namespace yarn::solvers {

/// A scalar function of x, dofs() long, with its gradient and Hessian.
class Objective {
 public:
  virtual ~Objective() = default;

  /// The number of unknowns.
  virtual Index dofs() const = 0;

  /// The function's value at x.
  virtual double value(const VecX& x) const = 0;

  /// Its gradient at x, written into `gradient`, which already has dofs() entries.
  virtual void gradient(const VecX& x, VecX& gradient) const = 0;

  /// The Hessian at x, already projected to positive semi-definite if the
  /// problem wants that. The returned matrix is owned by the objective and
  /// valid until the next call. Not const: evaluating it updates that matrix.
  virtual const SparseMatrix& hessian(const VecX& x) = 0;

  /// True when the last hessian() produced a different sparsity pattern from the
  /// one before, so a direct solver knows to re-analyse. Default false.
  virtual bool patternChanged() const { return false; }
};

}  // namespace yarn::solvers
