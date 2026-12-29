#pragma once

// Uniform cubic B-spline, the curve type of the yarn (paper, section 4).
// Segment i is shaped by control points i, i+1, i+2, i+3 and runs over u in [0, 1].

#include <Eigen/Core>

#include <array>

namespace yarn {

using Vec3 = Eigen::Vector3d;

/// Weights of the four control points of a segment at u.
constexpr std::array<double, 4> bsplineWeights(double u) {
  const double v = 1.0 - u;
  return {v * v * v / 6.0,
          (3.0 * u * u * u - 6.0 * u * u + 4.0) / 6.0,
          (-3.0 * u * u * u + 3.0 * u * u + 3.0 * u + 1.0) / 6.0,
          u * u * u / 6.0};
}

/// Derivatives of those weights with respect to u.
constexpr std::array<double, 4> bsplineWeightDerivatives(double u) {
  const double v = 1.0 - u;
  return {-v * v / 2.0,
          (3.0 * u * u - 4.0 * u) / 2.0,
          (-3.0 * u * u + 2.0 * u + 1.0) / 2.0,
          u * u / 2.0};
}

}  // namespace yarn
