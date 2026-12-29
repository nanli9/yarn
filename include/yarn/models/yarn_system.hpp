#pragma once

// The yarn as a DynamicSystem: its mass matrix, and its potential energy as a
// SUM OF ENERGY TERMS.
//
//     E(q) = term_1(q) + term_2(q) + ...
//
// Terms are added with addEnergy(); the system knows nothing about what each
// one computes. With no term added E is zero and a step is free flight.

#include "yarn/energies/energy_term.hpp"
#include "yarn/knit.hpp"
#include "yarn/models/dynamic_system.hpp"

#include <memory>
#include <vector>

namespace yarn::models {

/// The control points as one flat vector (x0 y0 z0 x1 ...), and back.
VecX flatten(const std::vector<Vec3>& points);
std::vector<Vec3> unflatten(const VecX& q);

class YarnSystem final : public DynamicSystem {
 public:
  /// `massPerLength` is the paper's m_unit (0.006 g/cm in its table 1). Throws
  /// std::invalid_argument when the yarn has fewer than 4 control points, its
  /// rest lengths do not match its segments, or the mass is not positive.
  YarnSystem(const Yarn& yarn, double massPerLength);

  /// Adds one term to E(q). Throws std::invalid_argument on a null term.
  void addEnergy(std::shared_ptr<energies::EnergyTerm> term);
  const std::vector<std::shared_ptr<energies::EnergyTerm>>& energyTerms() const { return terms_; }

  /// Holds all three coordinates of a control point where they are. Throws
  /// std::out_of_range on a bad index.
  void fixControlPoint(int controlPoint);
  void clearFixed();

  /// The yarn's initial control points, flattened: the starting x of a run.
  const VecX& restPositions() const { return restPositions_; }

  /// The load of a uniform acceleration (gravity): M times `acceleration`
  /// repeated for every control point.
  VecX uniformLoad(const Vec3& acceleration) const;

  int controlPointCount() const { return controlPointCount_; }

  // --- DynamicSystem ---------------------------------------------------------

  /// Three per control point.
  Index dofs() const override;

  /// The consistent mass of the paper (section 4.1):
  /// M_kl = integral of m(s) b_k(s) b_l(s) ds, with m(s) = m_unit * l_i on
  /// segment i, repeated for x, y and z. Built once, in the constructor.
  const SparseMatrix& mass() const override;

  /// The sum of the terms' energies.
  double potentialEnergy(const VecX& q) const override;
  /// The sum of the terms' gradients, zero on the fixed dofs.
  void potentialGradient(const VecX& q, VecX& gradient) const override;
  /// The sum of the terms' Hessians, with each fixed dof's row and column
  /// zeroed and 1 on the diagonal.
  const SparseMatrix& potentialHessian(const VecX& q, bool projectSpd) override;

  const std::vector<int>& fixedDofs() const override { return fixedDofs_; }

 private:
  int controlPointCount_;
  VecX restPositions_;
  SparseMatrix mass_;

  std::vector<std::shared_ptr<energies::EnergyTerm>> terms_;

  std::vector<int> fixedDofs_;  ///< sorted, no repeats
  std::vector<char> isFixed_;   ///< one flag per dof

  SparseMatrix hessian_;
  std::vector<Triplet> triplets_;  ///< kept between calls, so it is allocated once
};

}  // namespace yarn::models
