#pragma once

// Backward Euler, as a minimisation. step() builds an IncrementalPotential from
// a DynamicSystem and hands it to a NonlinearSolver (Newton).
//
// With M the mass matrix and dt the time step, the implicit step is
//
//     x_{n+1} = argmin_x  1 / (2 dt^2) * ||x - x_predicted||^2_M + E(x)
//
// with x_predicted = x_n + dt * v_n + dt^2 * M^-1 * f_external, and then
// v_{n+1} = (x_{n+1} - x_n) / dt.
//
// f_external is step()'s argument, not part of the system. It goes in as
// -f_external . x rather than through M^-1: the two differ by a constant, so
// they have the same minimiser, and this way needs no mass inverse, which the
// yarn's consistent (non-diagonal) mass does not have cheaply.
//
// Writing it as an energy rather than a root-find gives the line search a
// scalar to decrease. It also means this class implements no solver of its own:
// it builds an objective and hands it over.

#include "yarn/core/types.hpp"
#include "yarn/models/dynamic_system.hpp"
#include "yarn/solvers/nonlinear_solver.hpp"
#include "yarn/solvers/objective.hpp"
#include "yarn/state/mechanical_state.hpp"

#include <memory>
#include <string>

namespace yarn::integrators {

/// The objective backward Euler minimises. Exposed because it is useful on its
/// own: a test can check its gradient against finite differences without an
/// integrator in sight.
class IncrementalPotential final : public solvers::Objective {
 public:
  /// `system`, `predicted` and `externalForce` must outlive this object; the
  /// vectors have one entry per dof. `predicted` is x_n + dt * v_n.
  /// `externalForce` is applied as given, fixed dofs and all
  /// (BackwardEuler::step zeroes it there first), and may be empty. Throws
  /// std::invalid_argument when dt <= 0 or a vector has the wrong size.
  IncrementalPotential(models::DynamicSystem& system, const VecX& predicted,
                       const VecX& externalForce, double dt, bool projectSpd = true);

  Index dofs() const override;

  /// 1 / (2 dt^2) (x - predicted)^T M (x - predicted) + E(x) - f_external . x.
  double value(const VecX& x) const override;

  /// M (x - predicted) / dt^2 + gradient of E(x) - f_external, zero on the
  /// fixed dofs.
  void gradient(const VecX& x, VecX& gradient) const override;

  /// M / dt^2 + Hessian of E(x), as one matrix, formed on every call, with each
  /// fixed dof's row and column cleared but for the diagonal.
  const SparseMatrix& hessian(const VecX& x) override;

  /// The system's topologyChanged().
  bool patternChanged() const override;

 private:
  models::DynamicSystem* system_;
  const VecX* predicted_;
  const VecX* externalForce_;  ///< nullptr when the force is empty
  double dt_;
  bool projectSpd_;
  SparseMatrix hessian_;

  /// x - predicted, and M times it. A line search calls value() several times
  /// per Newton iteration, so they are kept rather than allocated per call.
  mutable VecX offset_;
  mutable VecX massOffset_;
};

/// Where each step's solve starts. Not the objective: every choice minimises
/// the same incremental potential, and a converged solve ends in the same place.
enum class InitialGuess {
  /// x_n, the last step's answer.
  Previous,
  /// x_n + dt v_n: where inertia alone carries each dof.
  Inertial,
  /// x_n + dt v_n + dt^2 M^-1 f_external, with M lumped (its row sums): where
  /// inertia and the load carry it, as if no energy held it back. The default.
  InertialAndAcceleration,
};

struct BackwardEulerOptions {
  InitialGuess start = InitialGuess::InertialAndAcceleration;
};

/// Advances a DynamicSystem through time, one implicit step at a time.
class BackwardEuler final {
 public:
  /// Throws std::invalid_argument on a null solver.
  explicit BackwardEuler(std::shared_ptr<solvers::NonlinearSolver> solver,
                         BackwardEulerOptions options = {});

  /// "backward_euler".
  std::string name() const;

  /// Advances `state` by `dt`, overwriting state.x and state.v, which must have
  /// system.dofs() entries.
  ///
  /// `externalForce` is everything that is not an energy term (gravity, a
  /// scripted load), one entry per dof, held constant over the step. An empty
  /// vector is no load. Its entries on fixed dofs are ignored: a pinned dof
  /// stays where it is put.
  ///
  /// A solve that does not converge is still written back; lastResult() says
  /// so. Throws std::invalid_argument on a vector of the wrong size or dt <= 0.
  void step(models::DynamicSystem& system, state::MechanicalState& state, double dt,
            const VecX& externalForce);

  /// How the last step's solve ended.
  const solvers::SolveResult& lastResult() const { return lastResult_; }

 private:
  std::shared_ptr<solvers::NonlinearSolver> solver_;
  BackwardEulerOptions options_;
  solvers::SolveResult lastResult_;

  VecX predicted_;      ///< kept between steps so it is allocated once
  VecX externalForce_;  ///< step()'s load with the fixed dofs zeroed, likewise
};

}  // namespace yarn::integrators
