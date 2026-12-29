#pragma once

// Whole-system vector and matrix types of the simulation.

#include <Eigen/Core>
#include <Eigen/SparseCore>

namespace yarn {

/// Sizes and loop counters; matches Eigen, so no conversions at call sites.
using Index = Eigen::Index;

/// The unknowns, flattened: x0 y0 z0 x1 y1 z1 ..., three per control point.
using VecX = Eigen::VectorXd;

/// Row-major with int indices (the CSR layout once compressed).
using SparseMatrix = Eigen::SparseMatrix<double, Eigen::RowMajor, int>;

/// For assembly. The index type must match SparseMatrix's.
using Triplet = Eigen::Triplet<double, int>;

}  // namespace yarn
