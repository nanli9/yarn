#include "yarn/knit.hpp"

#include <Eigen/Cholesky>
#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace yarn {

namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kTwoPi = 2.0 * kPi;

// Target points per spline segment in the least-squares fit.
constexpr int kFitSamples = 8;

// The fit of a piece also looks at this many segments of what comes next. Its
// last control points shape the start of the next piece too; fitted without
// that view they overshoot, and the error grows from stitch to stitch.
constexpr int kFitLookahead = 4;

// Intervals of Simpson's rule per segment: 11 quadrature points (paper, section 5.1).
constexpr int kSimpsonIntervals = 10;

double smoothstep(double x) {
  x = std::clamp(x, 0.0, 1.0);
  return x * x * (3.0 - 2.0 * x);
}

void validate(const KnitParams& p) {
  const auto require = [](bool ok, const char* message) {
    if (!ok) throw std::invalid_argument(message);
  };
  require(p.rows >= 1, "KnitParams: rows must be at least 1");
  require(p.stitchesPerRow >= 1, "KnitParams: stitchesPerRow must be at least 1");
  require(p.segmentsPerStitch >= 4, "KnitParams: segmentsPerStitch must be at least 4");
  require(p.segmentsPerTurn >= 1, "KnitParams: segmentsPerTurn must be at least 1");
  require(p.yarnRadius > 0.0 && p.stitchWidth > 0.0 && p.rowSpacing > 0.0,
          "KnitParams: yarnRadius, stitchWidth and rowSpacing must be positive");
  require(p.loopHeight > p.rowSpacing,
          "KnitParams: loopHeight must exceed rowSpacing, or the rows do not interlock");
  require(p.depthPlateau >= 0.0 && p.depthPlateau < 0.5, "KnitParams: depthPlateau must lie in [0, 0.5)");
  require(p.purlBlend > 0.0 && p.purlBlend <= kPi / 2.0,
          "KnitParams: purlBlend must lie in (0, pi/2]");
}

}  // namespace

double stitchSign(KnitStyle style, int row, int column) {
  switch (style) {
    case KnitStyle::Stockinette: return 1.0;
    case KnitStyle::Garter:      return row % 2 == 0 ? 1.0 : -1.0;
    case KnitStyle::Rib2x2:      return column % 4 < 2 ? 1.0 : -1.0;
  }
  return 1.0;
}

// ---------------------------------------------------------------------------
// Template curve
// ---------------------------------------------------------------------------

KnitPath::KnitPath(const KnitParams& params) : params_(params) {
  validate(params_);
  int segment = 0;
  const auto add = [&](PieceKind kind, int row, int column, int count) {
    pieces_.push_back({kind, row, column, segment, count});
    pieceOfSegment_.insert(pieceOfSegment_.end(), static_cast<std::size_t>(count),
                           static_cast<int>(pieces_.size()) - 1);
    segment += count;
  };
  const int width = params_.stitchesPerRow;
  for (int row = 0; row < params_.rows; ++row) {
    const bool rightward = row % 2 == 0;
    for (int i = 0; i < width; ++i) {
      const int column = rightward ? i : width - 1 - i;
      const bool knit = stitchSign(params_.style, row, column) > 0.0;
      add(knit ? PieceKind::Knit : PieceKind::Purl, row, column, params_.segmentsPerStitch);
    }
    if (row + 1 < params_.rows) {
      add(PieceKind::Turn, row, rightward ? width - 1 : 0, params_.segmentsPerTurn);
    }
  }
}

Vec3 KnitPath::point(int segment, double u) const {
  const Piece& piece = pieces_[static_cast<std::size_t>(pieceOfSegment_[static_cast<std::size_t>(segment)])];
  const double fraction = (segment - piece.firstSegment + u) / piece.segmentCount;
  if (piece.kind == PieceKind::Turn) return turnPoint(piece.row, fraction);
  const bool rightward = piece.row % 2 == 0;
  return loopPoint(piece.row, piece.column, kTwoPi * (rightward ? fraction : 1.0 - fraction));
}

// One loop, angle 0 .. 2 pi from its left foot over its head to its right foot.
//   x, y : the usual omega-shaped loop outline.
//   z    : the feet go behind the previous row's legs and the legs come forward
//          through the previous row's head (knit); a purl is the mirror image.
//          The upper half of a loop follows the stitch ABOVE it, because that
//          stitch decides on which side the head is passed.
Vec3 KnitPath::loopPoint(int row, int column, double angle) const {
  const KnitParams& p = params_;
  const double sign = stitchSign(p.style, row, column);
  const double signAbove = row + 1 < p.rows ? stitchSign(p.style, row + 1, column) : sign;

  const double foot = -sign * p.footDepth;
  const double head = -signAbove * p.footDepth;
  const double leg = 0.5 * (sign + signAbove) * p.legDepth;
  const double keys[5] = {foot, leg, head, leg, foot};

  const double q = std::clamp(angle / (kPi / 2.0), 0.0, 4.0);
  const int quarter = std::min(static_cast<int>(q), 3);
  const double ease = smoothstep((q - quarter - p.depthPlateau) / (1.0 - 2.0 * p.depthPlateau));
  double z = keys[quarter] + (keys[quarter + 1] - keys[quarter]) * ease;

  // Between a knit and a purl column the shared foot changes side: it passes
  // through the middle plane exactly where the two stitches meet.
  if (column > 0 && angle < p.purlBlend && stitchSign(p.style, row, column - 1) != sign) {
    z *= std::sin(0.5 * kPi * angle / p.purlBlend);
  }
  if (column + 1 < p.stitchesPerRow && angle > kTwoPi - p.purlBlend &&
      stitchSign(p.style, row, column + 1) != sign) {
    z *= std::sin(0.5 * kPi * (kTwoPi - angle) / p.purlBlend);
  }

  const double x = p.stitchWidth * (column + (angle + p.loopBulge * std::sin(2.0 * angle)) / kTwoPi);
  const double y = row * p.rowSpacing - 0.5 * p.loopHeight * std::cos(angle);
  return {x, y, z};
}

// Half circle that carries the yarn from the last foot of `row` up to the first
// foot of the next row, outside the swatch: right edge after even rows, left
// edge after odd rows.
Vec3 KnitPath::turnPoint(int row, double fraction) const {
  const KnitParams& p = params_;
  const bool rightEdge = row % 2 == 0;
  const int column = rightEdge ? p.stitchesPerRow - 1 : 0;
  const double edgeX = rightEdge ? p.stitchWidth * p.stitchesPerRow : 0.0;
  const double phi = kPi * fraction;
  const double radius = 0.5 * p.rowSpacing;

  const double zFrom = -stitchSign(p.style, row, column) * p.footDepth;
  const double zTo = -stitchSign(p.style, row + 1, column) * p.footDepth;

  const double x = edgeX + (rightEdge ? radius : -radius) * std::sin(phi);
  const double y = (row + 0.5) * p.rowSpacing - 0.5 * p.loopHeight - radius * std::cos(phi);
  const double z = zFrom + (zTo - zFrom) * 0.5 * (1.0 - std::cos(phi));
  return {x, y, z};
}

// ---------------------------------------------------------------------------
// Yarn
// ---------------------------------------------------------------------------

Vec3 Yarn::position(int segment, double u) const {
  const auto w = bsplineWeights(u);
  const auto* q = &controlPoints[static_cast<std::size_t>(segment)];
  return w[0] * q[0] + w[1] * q[1] + w[2] * q[2] + w[3] * q[3];
}

Vec3 Yarn::derivative(int segment, double u) const {
  const auto w = bsplineWeightDerivatives(u);
  const auto* q = &controlPoints[static_cast<std::size_t>(segment)];
  return w[0] * q[0] + w[1] * q[1] + w[2] * q[2] + w[3] * q[3];
}

double Yarn::totalLength() const {
  double total = 0.0;
  for (double length : restLength) total += length;
  return total;
}

namespace {

// Paper, section 6: lay down one piece at a time; find the least-squares
// B-spline for it, with the control points of earlier pieces held fixed.
// Addition to the paper: the fit window reaches kFitLookahead segments into
// the following pieces. The control points solved for that extra stretch are
// thrown away; the next piece solves for them again.
std::vector<Vec3> fitControlPoints(const KnitPath& path) {
  std::vector<Vec3> controlPoints;
  controlPoints.reserve(static_cast<std::size_t>(path.segmentCount()) + 3);

  for (const Piece& piece : path.pieces()) {
    const int known = static_cast<int>(controlPoints.size());
    const int pieceEnd = piece.firstSegment + piece.segmentCount;
    const int windowEnd = std::min(pieceEnd + kFitLookahead, path.segmentCount());
    const int kept = pieceEnd + 3 - known;       // control points this piece adds
    const int unknowns = windowEnd + 3 - known;  // kept ones plus the look-ahead ones

    // Normal equations of: sum_k weight_k(u) * q_(segment + k) = template point.
    Eigen::MatrixXd normal = Eigen::MatrixXd::Zero(unknowns, unknowns);
    Eigen::Matrix<double, Eigen::Dynamic, 3> rhs = Eigen::Matrix<double, Eigen::Dynamic, 3>::Zero(unknowns, 3);

    for (int segment = piece.firstSegment; segment < windowEnd; ++segment) {
      for (int sample = 0; sample < kFitSamples; ++sample) {
        const double u = (sample + 0.5) / kFitSamples;
        const auto weight = bsplineWeights(u);

        Vec3 target = path.point(segment, u);
        for (int k = 0; k < 4; ++k) {
          if (segment + k < known) target -= weight[static_cast<std::size_t>(k)] * controlPoints[static_cast<std::size_t>(segment + k)];
        }
        for (int k = 0; k < 4; ++k) {
          const int row = segment + k - known;
          if (row < 0) continue;
          rhs.row(row) += weight[static_cast<std::size_t>(k)] * target.transpose();
          for (int l = 0; l < 4; ++l) {
            const int col = segment + l - known;
            if (col >= 0) normal(row, col) += weight[static_cast<std::size_t>(k)] * weight[static_cast<std::size_t>(l)];
          }
        }
      }
    }

    const Eigen::Matrix<double, Eigen::Dynamic, 3> solution = normal.ldlt().solve(rhs);
    for (int i = 0; i < kept; ++i) controlPoints.emplace_back(solution.row(i).transpose());
  }
  return controlPoints;
}

// Arc length of every segment, by Simpson's rule on the speed |y'(u)|.
std::vector<double> segmentLengths(const Yarn& yarn) {
  std::vector<double> lengths(static_cast<std::size_t>(yarn.segmentCount()));
  for (int segment = 0; segment < yarn.segmentCount(); ++segment) {
    double sum = 0.0;
    for (int i = 0; i <= kSimpsonIntervals; ++i) {
      const double weight = (i == 0 || i == kSimpsonIntervals) ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
      sum += weight * yarn.derivative(segment, static_cast<double>(i) / kSimpsonIntervals).norm();
    }
    lengths[static_cast<std::size_t>(segment)] = sum / (3.0 * kSimpsonIntervals);
  }
  return lengths;
}

}  // namespace

Yarn buildKnitYarn(const KnitParams& params) {
  const KnitPath path(params);
  Yarn yarn;
  yarn.radius = params.yarnRadius;
  yarn.pieces = path.pieces();
  yarn.controlPoints = fitControlPoints(path);
  yarn.restLength = segmentLengths(yarn);
  return yarn;
}

}  // namespace yarn
