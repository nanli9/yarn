#pragma once

// One term of the potential energy E(q) of the yarn. YarnSystem holds a list of
// these and sums them, so adding a new kind of energy means writing one class
// that implements this interface and one call to YarnSystem::addEnergy. Nothing
// in the integrator or the solver changes.
//
// q is the flattened control points: x0 y0 z0 x1 y1 z1 ...

#include "yarn/core/types.hpp"

#include <string>
#include <vector>

namespace yarn::energies {

class EnergyTerm {
 public:
  virtual ~EnergyTerm() = default;

  /// A short name, for logs.
  virtual std::string name() const = 0;

  /// The term's energy at q.
  virtual double value(const VecX& q) const = 0;

  /// ADDS the term's gradient at q to `gradient` (it does not clear it first).
  virtual void addGradient(const VecX& q, VecX& gradient) const = 0;

  /// APPENDS the term's Hessian entries at q to `triplets`; entries with the
  /// same row and column are summed later. With `projectSpd` the term makes its
  /// contribution positive semi-definite, which Newton's linear solve needs.
  virtual void addHessian(const VecX& q, bool projectSpd,
                          std::vector<Triplet>& triplets) const = 0;
};

}  // namespace yarn::energies
