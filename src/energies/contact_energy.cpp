#include "yarn/energies/contact_energy.hpp"

#include <stdexcept>
#include <utility>

// PLACEHOLDER: see the header for the formula to implement.

namespace yarn::energies {

ContactEnergy::ContactEnergy(std::vector<double> restLength, double yarnRadius, double stiffness)
    : restLength_(std::move(restLength)), yarnRadius_(yarnRadius), stiffness_(stiffness) {
  if (!(yarnRadius > 0)) {
    throw std::invalid_argument("yarn: ContactEnergy: yarn radius must be positive");
  }
  if (!(stiffness >= 0)) {
    throw std::invalid_argument("yarn: ContactEnergy: stiffness must not be negative");
  }
}

std::string ContactEnergy::name() const { return "contact"; }

// TODO(contact): sum over the segment pairs in contact of the double integral
// of f(distance / diameter).
double ContactEnergy::value(const VecX& /*q*/) const { return 0.0; }

// TODO(contact): add the gradient of value() with respect to q.
void ContactEnergy::addGradient(const VecX& /*q*/, VecX& /*gradient*/) const {}

// TODO(contact): append the 24 x 24 block of each segment pair in contact (four
// control points each), projected to positive semi-definite when projectSpd is
// set.
void ContactEnergy::addHessian(const VecX& /*q*/, bool /*projectSpd*/,
                               std::vector<Triplet>& /*triplets*/) const {}

}  // namespace yarn::energies
