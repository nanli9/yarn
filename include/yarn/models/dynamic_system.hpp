#pragma once

// What an integrator needs from a physical system, and nothing more.
// YarnSystem implements it; BackwardEuler consumes it.
//
// The split from solvers::Objective is deliberate:
//
//   * a DynamicSystem is second-order in time -- mass, forces, state;
//   * an Objective is a function to minimise.
//
// An implicit integrator is what turns the first into the second. Backward
// Euler *is* the minimisation of an incremental potential, so it builds an
// Objective from this and hands it to a solver. That is why integrators and
// solvers are separate layers, and why either can be replaced without touching
// the other.

#include "yarn/core/types.hpp"

#include <vector>

namespace yarn::models {

/// A physical system as an integrator sees it. The state x is a flat vector of
/// dofs() entries.
class DynamicSystem {
 public:
  virtual ~DynamicSystem() = default;

  /// The number of degrees of freedom.
  virtual Index dofs() const = 0;

  /// The mass matrix M, dofs() x dofs().
  virtual const SparseMatrix& mass() const = 0;

  /// The potential energy E(x): every energy term, no loads.
  virtual double potentialEnergy(const VecX& x) const = 0;

  /// Its gradient at x, written over `gradient` (which already has dofs()
  /// entries), zero on the fixed dofs.
  virtual void potentialGradient(const VecX& x, VecX& gradient) const = 0;

  /// Its Hessian at x, with each fixed dof's row and column zeroed and 1 on the
  /// diagonal. `projectSpd` is passed down to the energy terms; an integrator
  /// that wants a factorisable matrix asks for it. The matrix is owned by the
  /// system and valid until the next call.
  virtual const SparseMatrix& potentialHessian(const VecX& x, bool projectSpd) = 0;

  /// Degrees of freedom held fixed, as indices into the flattened state.
  virtual const std::vector<int>& fixedDofs() const = 0;

  /// True when the sparsity pattern of the Hessian changed since the last step,
  /// so a direct solver knows to re-analyse.
  virtual bool topologyChanged() const { return false; }

  /// Resets topologyChanged(); BackwardEuler::step calls it after each step.
  virtual void clearTopologyChanged() {}
};

}  // namespace yarn::models
