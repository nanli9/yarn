// Geometric self-check of the initial knit configuration. No simulation.
//
// For each of the three knit styles it verifies that
//   1. the fitted spline stays within one yarn radius of the stitch template
//      (8 segments per loop cannot follow it exactly; a runaway fit is far off),
//   2. the yarn never overlaps itself (centre lines stay a diameter apart),
//   3. every loop is pulled through the loop below it the right way round:
//      seen from the front, a knit stitch passes under, over, over, under the
//      previous row, a purl stitch the opposite, and nothing else crosses.

#include "yarn/knit.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

namespace {

using yarn::Vec3;

constexpr int kSamplesPerSegment = 8;

struct Sample {
  Vec3 point;
  double arc;  // distance along the yarn
  int piece;
};

std::vector<Sample> sampleYarn(const yarn::Yarn& y) {
  std::vector<int> pieceOfSegment(static_cast<std::size_t>(y.segmentCount()));
  for (std::size_t p = 0; p < y.pieces.size(); ++p) {
    for (int s = 0; s < y.pieces[p].segmentCount; ++s) {
      pieceOfSegment[static_cast<std::size_t>(y.pieces[p].firstSegment + s)] = static_cast<int>(p);
    }
  }
  std::vector<Sample> samples;
  double arc = 0.0;
  for (int segment = 0; segment < y.segmentCount(); ++segment) {
    const int last = segment + 1 == y.segmentCount() ? kSamplesPerSegment : kSamplesPerSegment - 1;
    for (int i = 0; i <= last; ++i) {
      const Vec3 point = y.position(segment, static_cast<double>(i) / kSamplesPerSegment);
      if (!samples.empty()) arc += (point - samples.back().point).norm();
      samples.push_back({point, arc, pieceOfSegment[static_cast<std::size_t>(segment)]});
    }
  }
  return samples;
}

double fitError(const yarn::Yarn& y, const yarn::KnitPath& path) {
  double worst = 0.0;
  for (int segment = 0; segment < y.segmentCount(); ++segment) {
    for (int i = 0; i <= 16; ++i) {
      const double u = i / 16.0;
      worst = std::max(worst, (y.position(segment, u) - path.point(segment, u)).norm());
    }
  }
  return worst;
}

// Smallest distance between two parts of the centre line that are not simply
// neighbours along the yarn (more than `skip` apart along it).
double minimumGap(const std::vector<Sample>& samples, double skip) {
  double best = 1e300;
  for (std::size_t i = 0; i < samples.size(); ++i) {
    for (std::size_t j = i + 1; j < samples.size(); ++j) {
      if (samples[j].arc - samples[i].arc <= skip) continue;
      best = std::min(best, (samples[j].point - samples[i].point).squaredNorm());
    }
  }
  return std::sqrt(best);
}

struct Crossing {
  int olderPiece;
  int newerPiece;
  double newerArc;
  double newerMinusOlderZ;  // > 0: the newer strand passes in front
};

// Places where the yarn crosses itself when looked at from the front.
std::vector<Crossing> frontViewCrossings(const std::vector<Sample>& s) {
  std::vector<Crossing> crossings;
  const auto cross2 = [](double ax, double ay, double bx, double by) { return ax * by - ay * bx; };
  for (std::size_t i = 0; i + 1 < s.size(); ++i) {
    const Vec3 p = s[i].point, r = s[i + 1].point - p;
    for (std::size_t j = i + 2; j + 1 < s.size(); ++j) {
      const Vec3 q = s[j].point, e = s[j + 1].point - q;
      const double minX = std::min(q.x(), q.x() + e.x()), maxX = std::max(q.x(), q.x() + e.x());
      if (maxX < std::min(p.x(), p.x() + r.x()) || minX > std::max(p.x(), p.x() + r.x())) continue;
      const double denominator = cross2(r.x(), r.y(), e.x(), e.y());
      if (denominator == 0.0) continue;
      const Vec3 d = q - p;
      const double a = cross2(d.x(), d.y(), e.x(), e.y()) / denominator;
      const double b = cross2(d.x(), d.y(), r.x(), r.y()) / denominator;
      if (a < 0.0 || a >= 1.0 || b < 0.0 || b >= 1.0) continue;
      const double zOlder = p.z() + a * r.z();
      const double zNewer = q.z() + b * e.z();
      crossings.push_back({s[i].piece, s[j].piece, s[j].arc + b * (s[j + 1].arc - s[j].arc), zNewer - zOlder});
    }
  }
  return crossings;
}

bool interlocked(const yarn::Yarn& y, const std::vector<Crossing>& crossings, int rows, int stitchesPerRow) {
  bool ok = true;
  int reported = 0;
  const auto report = [&reported] { return ++reported <= 5; };  // keep a failing run readable
  std::map<int, std::vector<Crossing>> perStitch;
  for (const Crossing& c : crossings) {
    const yarn::Piece& older = y.pieces[static_cast<std::size_t>(c.olderPiece)];
    const yarn::Piece& newer = y.pieces[static_cast<std::size_t>(c.newerPiece)];
    if (older.kind == yarn::PieceKind::Turn || newer.kind == yarn::PieceKind::Turn || newer.row != older.row + 1) {
      if (report()) std::printf("    unexpected crossing between rows %d and %d\n", older.row, newer.row);
      ok = false;
      continue;
    }
    perStitch[c.newerPiece].push_back(c);
  }
  int stitchesAboveFirstRow = 0;
  for (std::size_t p = 0; p < y.pieces.size(); ++p) {
    const yarn::Piece& piece = y.pieces[p];
    if (piece.kind == yarn::PieceKind::Turn || piece.row == 0) continue;
    ++stitchesAboveFirstRow;
    std::vector<Crossing>& list = perStitch[static_cast<int>(p)];
    std::sort(list.begin(), list.end(), [](const Crossing& a, const Crossing& b) { return a.newerArc < b.newerArc; });
    const double sign = piece.kind == yarn::PieceKind::Knit ? 1.0 : -1.0;
    const double expected[4] = {-sign, sign, sign, -sign};
    bool stitchOk = list.size() == 4;
    for (std::size_t i = 0; stitchOk && i < 4; ++i) stitchOk = list[i].newerMinusOlderZ * expected[i] > 0.0;
    if (!stitchOk) {
      if (report()) std::printf("    stitch row %d column %d is not pulled through correctly (%zu crossings)\n", piece.row,
                  piece.column, list.size());
      ok = false;
    }
  }
  return ok && stitchesAboveFirstRow == (rows - 1) * stitchesPerRow;
}

bool checkSwatch(yarn::KnitStyle style, const char* name, int rows, int stitchesPerRow) {
  yarn::KnitParams params;
  params.style = style;
  params.rows = rows;
  params.stitchesPerRow = stitchesPerRow;

  const yarn::Yarn y = yarn::buildKnitYarn(params);
  const yarn::KnitPath path(params);
  const std::vector<Sample> samples = sampleYarn(y);
  const double diameter = 2.0 * y.radius;

  const double error = fitError(y, path);
  const double gap = minimumGap(samples, 4.0 * diameter);
  const std::vector<Crossing> crossings = frontViewCrossings(samples);
  const bool locked = interlocked(y, crossings, rows, stitchesPerRow);

  const bool ok = error < y.radius && gap >= diameter && locked;
  std::printf("  %-12s %2d x %-2d  fit error %.4f cm   smallest gap %.3f cm (%.2f diameters)   interlocking %s   %s\n",
              name, rows, stitchesPerRow, error, gap, gap / diameter, locked ? "ok" : "WRONG", ok ? "PASS" : "FAIL");
  return ok;
}

}  // namespace

int main() {
  const struct {
    yarn::KnitStyle style;
    const char* name;
  } styles[] = {{yarn::KnitStyle::Stockinette, "stockinette"},
                {yarn::KnitStyle::Garter, "garter"},
                {yarn::KnitStyle::Rib2x2, "2-2 rib"}};

  bool ok = true;
  std::printf("rows x stitches\n");
  for (const auto& s : styles) {
    ok = checkSwatch(s.style, s.name, 6, 8) && ok;
    ok = checkSwatch(s.style, s.name, 3, 5) && ok;  // odd size: rib repeat cut short
  }

  // Full-size sample of the paper: fit quality and bookkeeping only.
  for (const auto& s : styles) {
    yarn::KnitParams params;
    params.style = s.style;
    const yarn::Yarn y = yarn::buildKnitYarn(params);
    const double error = fitError(y, yarn::KnitPath(params));
    const bool sizeOk = y.segmentCount() == static_cast<int>(y.restLength.size()) && error < y.radius;
    std::printf("  %-12s %2d x %-2d  fit error %.4f cm   %d control points, %d segments, %.1f cm of yarn   %s\n",
                s.name, params.rows, params.stitchesPerRow, error, static_cast<int>(y.controlPoints.size()),
                y.segmentCount(), y.totalLength(), sizeOk ? "PASS" : "FAIL");
    ok = sizeOk && ok;
  }

  std::printf(ok ? "all checks passed\n" : "CHECKS FAILED\n");
  return ok ? 0 : 1;
}
