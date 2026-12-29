#include "yarn/models/yarn_system.hpp"

#include "yarn/bspline.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

namespace yarn::models {

namespace {

// Gauss-Legendre with 4 points on [0, 1]. Exact up to degree 7, and the product
// of two cubic weights has degree 6, so the mass matrix below is exact.
constexpr std::array<double, 4> kGaussPoint = {
    0.5 - 0.5 * 0.8611363115940526, 0.5 - 0.5 * 0.3399810435848563,
    0.5 + 0.5 * 0.3399810435848563, 0.5 + 0.5 * 0.8611363115940526};
constexpr std::array<double, 4> kGaussWeight = {
    0.5 * 0.3478548451374538, 0.5 * 0.6521451548625461,
    0.5 * 0.6521451548625461, 0.5 * 0.3478548451374538};

// integral over [0, 1] of w_a(u) w_b(u) du, for the four weights of a segment.
std::array<std::array<double, 4>, 4> weightProducts() {
  std::array<std::array<double, 4>, 4> products{};
  for (std::size_t g = 0; g < kGaussPoint.size(); ++g) {
    const std::array<double, 4> w = bsplineWeights(kGaussPoint[g]);
    for (std::size_t a = 0; a < 4; ++a) {
      for (std::size_t b = 0; b < 4; ++b) {
        products[a][b] += kGaussWeight[g] * w[a] * w[b];
      }
    }
  }
  return products;
}

}  // namespace

VecX flatten(const std::vector<Vec3>& points) {
  VecX q(static_cast<Index>(points.size()) * 3);
  for (std::size_t k = 0; k < points.size(); ++k) {
    q.segment<3>(static_cast<Index>(k) * 3) = points[k];
  }
  return q;
}

std::vector<Vec3> unflatten(const VecX& q) {
  if (q.size() % 3 != 0) {
    throw std::invalid_argument("yarn: unflatten: the vector is not three entries per point");
  }
  std::vector<Vec3> points(static_cast<std::size_t>(q.size() / 3));
  for (std::size_t k = 0; k < points.size(); ++k) {
    points[k] = q.segment<3>(static_cast<Index>(k) * 3);
  }
  return points;
}

YarnSystem::YarnSystem(const Yarn& yarn, double massPerLength)
    : controlPointCount_(static_cast<int>(yarn.controlPoints.size())) {
  if (controlPointCount_ < 4) {
    throw std::invalid_argument("yarn: YarnSystem: a yarn needs at least 4 control points");
  }
  if (static_cast<int>(yarn.restLength.size()) != controlPointCount_ - 3) {
    throw std::invalid_argument(
        "yarn: YarnSystem: the yarn must have one rest length per spline segment");
  }
  if (!(massPerLength > 0)) {
    throw std::invalid_argument("yarn: YarnSystem: mass per length must be positive");
  }

  restPositions_ = flatten(yarn.controlPoints);
  isFixed_.assign(static_cast<std::size_t>(dofs()), 0);

  // Segment i spreads its mass, m_unit * l_i, over its control points i..i+3.
  const std::array<std::array<double, 4>, 4> products = weightProducts();
  const int segments = controlPointCount_ - 3;
  std::vector<Triplet> entries;
  entries.reserve(static_cast<std::size_t>(segments) * 16 * 3);
  for (int i = 0; i < segments; ++i) {
    const double segmentMass = massPerLength * yarn.restLength[static_cast<std::size_t>(i)];
    for (int a = 0; a < 4; ++a) {
      for (int b = 0; b < 4; ++b) {
        const double value =
            segmentMass * products[static_cast<std::size_t>(a)][static_cast<std::size_t>(b)];
        for (int axis = 0; axis < 3; ++axis) {
          entries.emplace_back(3 * (i + a) + axis, 3 * (i + b) + axis, value);
        }
      }
    }
  }
  mass_.resize(dofs(), dofs());
  mass_.setFromTriplets(entries.begin(), entries.end());
  mass_.makeCompressed();

  hessian_.resize(dofs(), dofs());
}

void YarnSystem::addEnergy(std::shared_ptr<energies::EnergyTerm> term) {
  if (!term) throw std::invalid_argument("yarn: YarnSystem: energy term is null");
  terms_.push_back(std::move(term));
}

void YarnSystem::fixControlPoint(int controlPoint) {
  if (controlPoint < 0 || controlPoint >= controlPointCount_) {
    throw std::out_of_range("yarn: YarnSystem: no control point " +
                            std::to_string(controlPoint));
  }
  for (int axis = 0; axis < 3; ++axis) {
    const int dof = 3 * controlPoint + axis;
    if (isFixed_[static_cast<std::size_t>(dof)]) continue;
    isFixed_[static_cast<std::size_t>(dof)] = 1;
    fixedDofs_.insert(std::upper_bound(fixedDofs_.begin(), fixedDofs_.end(), dof), dof);
  }
}

void YarnSystem::clearFixed() {
  fixedDofs_.clear();
  std::fill(isFixed_.begin(), isFixed_.end(), char{0});
}

VecX YarnSystem::uniformLoad(const Vec3& acceleration) const {
  VecX repeated(dofs());
  for (int k = 0; k < controlPointCount_; ++k) repeated.segment<3>(3 * k) = acceleration;
  return mass_ * repeated;
}

Index YarnSystem::dofs() const { return static_cast<Index>(controlPointCount_) * 3; }

const SparseMatrix& YarnSystem::mass() const { return mass_; }

double YarnSystem::potentialEnergy(const VecX& q) const {
  double energy = 0.0;
  for (const auto& term : terms_) energy += term->value(q);
  return energy;
}

void YarnSystem::potentialGradient(const VecX& q, VecX& gradient) const {
  gradient.setZero();
  for (const auto& term : terms_) term->addGradient(q, gradient);
  for (const int dof : fixedDofs_) gradient[dof] = 0.0;
}

const SparseMatrix& YarnSystem::potentialHessian(const VecX& q, bool projectSpd) {
  triplets_.clear();
  for (const auto& term : terms_) term->addHessian(q, projectSpd, triplets_);

  // Dirichlet elimination: drop every entry in a fixed dof's row or column,
  // then put 1 on its diagonal so the matrix stays factorisable.
  if (!fixedDofs_.empty()) {
    std::erase_if(triplets_, [this](const Triplet& t) {
      return isFixed_[static_cast<std::size_t>(t.row())] ||
             isFixed_[static_cast<std::size_t>(t.col())];
    });
    for (const int dof : fixedDofs_) triplets_.emplace_back(dof, dof, 1.0);
  }

  hessian_.setFromTriplets(triplets_.begin(), triplets_.end());
  return hessian_;
}

}  // namespace yarn::models
