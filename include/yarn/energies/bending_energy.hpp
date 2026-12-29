#pragma once

// PLACEHOLDER. The class exists so the structure is complete, but it computes
// nothing yet: the energy is 0 and it adds no gradient and no Hessian.
//
// To be implemented (paper, equation 4), for every spline segment i:
//
//     E_bend_i = k_bend * l_i * integral over [0, 1] of kappa_i(s)^2 ds
//     kappa_i(s) = |y_i'(s) x y_i''(s)| / |y_i'(s)|^3
//
// with l_i the rest length of the segment, and the integral taken by Simpson's
// rule at 11 points per segment (paper, section 5.1).

#include "yarn/energies/energy_term.hpp"

#include <vector>

namespace yarn::energies {

class BendingEnergy final : public EnergyTerm {
 public:
  /// `restLength` has one entry per spline segment. Throws
  /// std::invalid_argument on a negative stiffness.
  BendingEnergy(std::vector<double> restLength, double stiffness);

  /// "bending".
  std::string name() const override;

  double value(const VecX& q) const override;
  void addGradient(const VecX& q, VecX& gradient) const override;
  void addHessian(const VecX& q, bool projectSpd, std::vector<Triplet>& triplets) const override;

  double stiffness() const { return stiffness_; }
  const std::vector<double>& restLength() const { return restLength_; }

 private:
  std::vector<double> restLength_;
  double stiffness_;
};

}  // namespace yarn::energies
