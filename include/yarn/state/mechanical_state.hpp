#pragma once

// Positions and velocities: what an integrator advances. BackwardEuler::step
// reads and overwrites one.

#include "yarn/core/types.hpp"

namespace yarn::state {

/// The mechanical state of a system, flattened. For a yarn, x holds the
/// control points (three entries each) and v their velocities.
///
/// Passive data: no member computes anything.
struct MechanicalState {
  VecX x;  ///< current positions
  VecX v;  ///< velocities, the same layout as x

  /// The length of x.
  Index dofs() const { return x.size(); }
};

}  // namespace yarn::state
