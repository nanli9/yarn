#include "yarn/energies/bending_energy.hpp"

#include <stdexcept>
#include <utility>

// PLACEHOLDER: see the header for the formula to implement.

namespace yarn::energies {

BendingEnergy::BendingEnergy(std::vector<double> restLength, double stiffness)
    : restLength_(std::move(restLength)), stiffness_(stiffness) {
  if (!(stiffness >= 0)) {
    throw std::invalid_argument("yarn: BendingEnergy: stiffness must not be negative");
  }
}

std::string BendingEnergy::name() const { return "bending"; }

// TODO(bending): sum of k_bend * l_i * integral of kappa_i^2 over the segments.
double BendingEnergy::value(const VecX& /*q*/) const { return 0.0; }

// TODO(bending): add the gradient of value() with respect to q.
void BendingEnergy::addGradient(const VecX& /*q*/, VecX& /*gradient*/) const {}

// TODO(bending): append the 12 x 12 block of each segment (its four control
// points), projected to positive semi-definite when projectSpd is set.
void BendingEnergy::addHessian(const VecX& /*q*/, bool /*projectSpd*/,
                               std::vector<Triplet>& /*triplets*/) const {}

}  // namespace yarn::energies
