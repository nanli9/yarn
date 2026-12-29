#include "yarn/integrators/backward_euler.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Backward Euler as a minimisation: IncrementalPotential is the objective
// (value, gradient, Hessian), and BackwardEuler::step builds it and hands it to
// the solver. tests/sim_check.cpp checks the gradient and the Hessian against
// central differences, and that a step with no energy is exact free flight.

namespace yarn::integrators {

// ---------------------------------------------------------------------------
// IncrementalPotential
// ---------------------------------------------------------------------------

IncrementalPotential::IncrementalPotential(models::DynamicSystem& system, const VecX& predicted,
                                           const VecX& externalForce, double dt, bool projectSpd)
    : system_(&system),
      predicted_(&predicted),
      externalForce_(externalForce.size() != 0 ? &externalForce : nullptr),
      dt_(dt),
      projectSpd_(projectSpd) {
  if (!(dt > 0)) {
    throw std::invalid_argument("yarn: IncrementalPotential: dt must be positive");
  }
  if (predicted.size() != system.dofs()) {
    throw std::invalid_argument("yarn: IncrementalPotential: predicted has the wrong size");
  }
  if (externalForce.size() != 0 && externalForce.size() != system.dofs()) {
    throw std::invalid_argument("yarn: IncrementalPotential: externalForce has the wrong size");
  }
}

Index IncrementalPotential::dofs() const { return system_->dofs(); }

// The incremental potential:
//
//     1 / (2 dt^2) * (x - predicted)^T M (x - predicted)  +  E(x)  -  f_external . x
//
// The inertia term is what makes this a dynamic step rather than a static
// solve: it pulls x towards where the last velocity was heading, weighted by
// mass. The last term is the work of a load held constant over the step.
double IncrementalPotential::value(const VecX& x) const {
  offset_ = x - *predicted_;
  massOffset_.noalias() = system_->mass() * offset_;

  double energy = 0.5 / (dt_ * dt_) * offset_.dot(massOffset_) + system_->potentialEnergy(x);
  if (externalForce_ != nullptr) energy -= externalForce_->dot(x);
  return energy;
}

// The gradient of value():
//
//     M (x - predicted) / dt^2  +  gradient of E(x)  -  f_external
//
// then zero on the fixed dofs again, because the inertia term puts a value back
// on them. That zeroing is the pin: without it Newton would step a pinned dof
// off its pin.
void IncrementalPotential::gradient(const VecX& x, VecX& gradient) const {
  system_->potentialGradient(x, gradient);

  offset_ = x - *predicted_;
  massOffset_.noalias() = system_->mass() * offset_;

  gradient += massOffset_ / (dt_ * dt_);
  if (externalForce_ != nullptr) gradient -= *externalForce_;

  for (const int dof : system_->fixedDofs()) gradient[dof] = 0.0;
}

// M / dt^2 + Hessian of E(x), as one matrix.
//
// The system has already cleared each fixed dof's row and column, leaving 1 on
// the diagonal. The yarn's mass is not diagonal, so adding it puts the coupling
// between a fixed dof and its neighbours back, and Newton would then move the
// pin. So clear them again, the diagonal excepted: with the gradient zero
// there, the step for a fixed dof is zero whatever positive number the diagonal
// holds.
const SparseMatrix& IncrementalPotential::hessian(const VecX& x) {
  const SparseMatrix& h = system_->potentialHessian(x, projectSpd_);

  hessian_ = (1.0 / (dt_ * dt_)) * system_->mass() + h;

  const std::vector<int>& fixed = system_->fixedDofs();
  if (fixed.empty()) return hessian_;

  std::vector<char> isFixed(static_cast<std::size_t>(hessian_.rows()), 0);
  for (const int dof : fixed) isFixed[static_cast<std::size_t>(dof)] = 1;
  for (int row = 0; row < hessian_.outerSize(); ++row) {
    for (SparseMatrix::InnerIterator it(hessian_, row); it; ++it) {
      if (it.col() == row) continue;
      if (isFixed[static_cast<std::size_t>(row)] || isFixed[static_cast<std::size_t>(it.col())]) {
        it.valueRef() = 0.0;
      }
    }
  }
  return hessian_;
}

bool IncrementalPotential::patternChanged() const { return system_->topologyChanged(); }

// ---------------------------------------------------------------------------
// BackwardEuler
// ---------------------------------------------------------------------------

BackwardEuler::BackwardEuler(std::shared_ptr<solvers::NonlinearSolver> solver,
                             BackwardEulerOptions options)
    : solver_(std::move(solver)), options_(options) {
  if (!solver_) throw std::invalid_argument("yarn: BackwardEuler: solver is null");
}

std::string BackwardEuler::name() const { return "backward_euler"; }

// One implicit step:
//
//   1. predicted = x + dt * v
//   2. the external force, copied with every fixed dof zeroed: a pinned dof
//      feels no load
//   3. choose where the solve starts (InitialGuess), pinned dofs excepted
//   4. IncrementalPotential problem(system, predicted, load, dt);
//      lastResult_ = solver_->solve(problem, x)
//   5. v = (x_new - x_old) / dt
//   6. system.clearTopologyChanged()
//
// A solve that did not converge is still written back: the state is the best
// iterate found, and lastResult() is how a caller finds out.
void BackwardEuler::step(models::DynamicSystem& system, state::MechanicalState& state, double dt,
                         const VecX& externalForce) {
  const Index dofs = system.dofs();

  if (state.x.size() != dofs || state.v.size() != dofs) {
    throw std::invalid_argument("yarn: BackwardEuler: the state does not have " +
                                std::to_string(dofs) + " entries");
  }
  if (externalForce.size() != 0 && externalForce.size() != dofs) {
    throw std::invalid_argument("yarn: BackwardEuler: externalForce has " +
                                std::to_string(externalForce.size()) +
                                " entries but the system has " + std::to_string(dofs) + " dofs");
  }

  VecX& x = state.x;
  VecX& v = state.v;

  predicted_ = x + dt * v;

  // Kept because the velocity (5 above) needs it and the solve overwrites x.
  const VecX previous = x;

  const std::vector<int>& fixed = system.fixedDofs();

  // The caller's load stays theirs: the fixed dofs are zeroed in a copy.
  const VecX noLoad;
  const VecX* load = &noLoad;
  if (externalForce.size() != 0) {
    externalForce_ = externalForce;
    for (const int dof : fixed) externalForce_[dof] = 0.0;
    load = &externalForce_;
  }

  IncrementalPotential problem(system, predicted_, *load, dt);

  // Where the solve starts. Pinned dofs go back to what the caller wrote: a
  // start is a guess, and a pin is not one. If the energy at the start is not
  // finite no solver can take a step from it, so the solve then starts from
  // x_n, the last step's answer.
  if (options_.start != InitialGuess::Previous) {
    x = predicted_;

    // dt^2 times the load's acceleration, M^-1 f with M lumped: per dof, f over
    // its row of M summed. The load is already zero on the fixed dofs.
    if (load != &noLoad && options_.start == InitialGuess::InertialAndAcceleration) {
      const VecX rowMass = system.mass() * VecX::Ones(dofs);
      for (Index i = 0; i < dofs; ++i) {
        if (rowMass[i] > 0) x[i] += dt * dt * (*load)[i] / rowMass[i];
      }
    }

    for (const int dof : fixed) x[dof] = previous[dof];
    if (!std::isfinite(problem.value(x))) x = previous;
  }

  lastResult_ = solver_->solve(problem, x);

  v = (x - previous) / dt;

  system.clearTopologyChanged();
}

}  // namespace yarn::integrators
