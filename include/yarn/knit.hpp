#pragma once

// Initial configuration of a knitted swatch made of ONE yarn.
// Follows section 6 of Kaldor, James, Marschner, "Simulating Knitted Cloth at
// the Yarn Level" (2008): stitches are laid down one at a time and a cubic
// B-spline is fitted to each by least squares, keeping the control points the
// previous stitch already placed. Nothing here simulates anything.

#include "yarn/bspline.hpp"

#include <vector>

namespace yarn {

/// The three knitting patterns of the paper (its figure 2).
enum class KnitStyle {
  Stockinette,  ///< every stitch is a knit
  Garter,       ///< rows alternate between knit and purl
  Rib2x2,       ///< each row repeats 2 knit stitches, 2 purl stitches
};

/// Size of the swatch and shape of one loop. Lengths are in centimetres.
/// The defaults leave the yarn clear of itself in all three styles (checked by
/// tests/knit_check.cpp); the loops are deliberately loose, as the paper's
/// relaxation step is what tightens them.
struct KnitParams {
  KnitStyle style = KnitStyle::Stockinette;
  int rows = 42;            ///< paper's samples: 42 rows of 32 stitches
  int stitchesPerRow = 32;
  int segmentsPerStitch = 8;  ///< spline segments per loop (paper, table 2)
  int segmentsPerTurn = 2;    ///< spline segments of the U-turn that joins two rows

  double yarnRadius = 0.125;  ///< paper, table 1
  double stitchWidth = 1.5;   ///< distance between neighbouring loops in a row
  double rowSpacing = 1.0;    ///< distance between rows
  double loopHeight = 1.8;    ///< foot-to-head height of a loop; must exceed rowSpacing
  double loopBulge = 1.5;     ///< how far the loop head widens beyond its neck
  double footDepth = 0.4;     ///< how far feet and heads sit behind (knit) or in front (purl)
  double legDepth = 0.2;      ///< how far the legs sit in front (knit) or behind (purl)
  double depthPlateau = 0.1;  ///< share of each quarter loop where the depth holds still, in [0, 0.5)
  double purlBlend = 1.3;     ///< length, in loop angle, of a knit-to-purl change of side
};

/// +1 for a knit stitch, -1 for a purl stitch, seen from the front (+z).
double stitchSign(KnitStyle style, int row, int column);

enum class PieceKind { Knit, Purl, Turn };

/// One stitch, or one U-turn at the end of a row, and the spline segments it owns.
struct Piece {
  PieceKind kind;
  int row;           ///< for a turn: the row it leaves
  int column;        ///< for a turn: the edge column it sits next to
  int firstSegment;
  int segmentCount;
};

/// The template curve: the hand-designed shape every stitch is fitted to.
/// The yarn runs left to right on even rows and right to left on odd rows.
class KnitPath {
 public:
  explicit KnitPath(const KnitParams& params);

  const std::vector<Piece>& pieces() const { return pieces_; }
  int segmentCount() const { return static_cast<int>(pieceOfSegment_.size()); }

  /// Point of the template that segment `segment` should reach at u in [0, 1].
  Vec3 point(int segment, double u) const;

 private:
  Vec3 loopPoint(int row, int column, double angle) const;
  Vec3 turnPoint(int row, double fraction) const;

  KnitParams params_;
  std::vector<Piece> pieces_;
  std::vector<int> pieceOfSegment_;
};

/// The initialised yarn. The control points are the degrees of freedom.
struct Yarn {
  double radius = 0.0;
  std::vector<Vec3> controlPoints;  ///< m points
  std::vector<double> restLength;   ///< arc length of each of the m - 3 segments
  std::vector<Piece> pieces;        ///< which segments belong to which stitch

  int segmentCount() const { return static_cast<int>(controlPoints.size()) - 3; }
  Vec3 position(int segment, double u) const;
  Vec3 derivative(int segment, double u) const;
  double totalLength() const;
};

/// Builds the swatch. Throws std::invalid_argument on unusable parameters.
Yarn buildKnitYarn(const KnitParams& params);

}  // namespace yarn
