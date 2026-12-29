#pragma once

// PLACEHOLDER. The class exists so the structure is complete, but it computes
// nothing yet: the energy is 0 and it adds no gradient and no Hessian.
//
// To be implemented (paper, equations 7 and 8), for every pair of spline
// segments i, j with |i - j| > 1:
//
//     E_contact_(i,j) = k_contact * l_i * l_j *
//         double integral over [0, 1]^2 of f(|y_j(s') - y_i(s)| / (2 r)) ds ds'
//
//     f(d) = 1 / d^2 + d^2 - 2   for d < 1,   0 otherwise
//
// with r the yarn radius and l_i the rest length of segment i. The energy is
// zero until two pieces of yarn are closer than one diameter.
//
// Once implemented, the set of segment pairs in contact changes from step to
// step, and with it the sparsity pattern of the Hessian. YarnSystem will then
// have to report that through topologyChanged().

#include "yarn/energies/energy_term.hpp"

#include <vector>

namespace yarn::energies {

class ContactEnergy final : public EnergyTerm {
 public:
  /// `restLength` has one entry per spline segment. Throws
  /// std::invalid_argument on a non-positive radius or a negative stiffness.
  ContactEnergy(std::vector<double> restLength, double yarnRadius, double stiffness);

  /// "contact".
  std::string name() const override;

  double value(const VecX& q) const override;
  void addGradient(const VecX& q, VecX& gradient) const override;
  void addHessian(const VecX& q, bool projectSpd, std::vector<Triplet>& triplets) const override;

  double stiffness() const { return stiffness_; }
  double yarnRadius() const { return yarnRadius_; }
  const std::vector<double>& restLength() const { return restLength_; }

 private:
  std::vector<double> restLength_;
  double yarnRadius_;
  double stiffness_;
};

}  // namespace yarn::energies
