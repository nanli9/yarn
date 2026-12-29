// Viewer for the initial knit configuration (no simulation).
//
//   knit_viewer [--style stockinette|garter|rib] [--rows N] [--stitches N]
//               [--stripes] [--control-points] [--screenshot file.png]

#include "yarn/knit.hpp"

#include "polyscope/curve_network.h"
#include "polyscope/point_cloud.h"
#include "polyscope/polyscope.h"

#include "imgui.h"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <string_view>
#include <vector>

namespace {

constexpr std::array<const char*, 3> kStyleNames = {"Stockinette", "Garter", "2-2 Rib"};

// Tube is drawn through this many points per spline segment.
constexpr int kDrawSamplesPerSegment = 6;

// Wool look: Polyscope's "clay" material is fully matte (no highlight), which
// is what a fuzzy yarn looks like; the colour is a warm camel wool.
constexpr const char* kWoolMaterial = "clay";
const glm::vec3 kWoolColour{0.78f, 0.55f, 0.33f};
// Optional two-colour rows, as in the paper's photographs, to read the pattern.
const glm::vec3 kStripeA{0.72f, 0.16f, 0.18f};
const glm::vec3 kStripeB{0.20f, 0.27f, 0.52f};
// Sizes used while the control points are shown, as fractions of the yarn radius.
constexpr double kCentreLineRadius = 0.3;
constexpr double kControlPointRadius = 0.5;

struct Viewer {
  yarn::KnitParams params;
  yarn::Yarn yarn;
  bool stripes = false;
  bool showControlPoints = false;

  void rebuild() {
    yarn = yarn::buildKnitYarn(params);

    std::vector<glm::vec3> nodes;
    std::vector<glm::vec3> stripeColours;
    for (const yarn::Piece& piece : yarn.pieces) {
      const glm::vec3 colour = piece.row % 2 == 0 ? kStripeA : kStripeB;
      for (int s = 0; s < piece.segmentCount; ++s) {
        const int segment = piece.firstSegment + s;
        const bool lastSegment = segment + 1 == yarn.segmentCount();
        for (int i = 0; i < kDrawSamplesPerSegment + (lastSegment ? 1 : 0); ++i) {
          const yarn::Vec3 p = yarn.position(segment, static_cast<double>(i) / kDrawSamplesPerSegment);
          nodes.emplace_back(static_cast<float>(p.x()), static_cast<float>(p.y()), static_cast<float>(p.z()));
          stripeColours.push_back(colour);
        }
      }
    }

    polyscope::CurveNetwork* tube = polyscope::registerCurveNetworkLine("yarn", nodes);
    // True yarn radius, in scene units. Many control points lie inside that tube,
    // so while they are shown the yarn is drawn as a thin centre line instead.
    const double drawnRadius = showControlPoints ? kCentreLineRadius * yarn.radius : yarn.radius;
    tube->setRadius(static_cast<float>(drawnRadius), false);
    tube->setMaterial(kWoolMaterial);
    tube->setColor(kWoolColour);
    tube->addNodeColorQuantity("row stripes", stripeColours)->setEnabled(stripes);

    // The degrees of freedom: every control point of the cubic B-spline.
    std::vector<glm::vec3> controlPoints;
    controlPoints.reserve(yarn.controlPoints.size());
    for (const yarn::Vec3& q : yarn.controlPoints) {
      controlPoints.emplace_back(static_cast<float>(q.x()), static_cast<float>(q.y()), static_cast<float>(q.z()));
    }
    polyscope::PointCloud* cloud = polyscope::registerPointCloud("control points", controlPoints);
    cloud->setPointRadius(kControlPointRadius * yarn.radius, false);
    cloud->setMaterial(kWoolMaterial);
    cloud->setPointColor(glm::vec3{0.15f, 0.15f, 0.15f});
    cloud->setEnabled(showControlPoints);
  }

  void drawPanel() {
    ImGui::PushItemWidth(170.0f);

    int style = static_cast<int>(params.style);
    if (ImGui::Combo("Knit style", &style, kStyleNames.data(), static_cast<int>(kStyleNames.size()))) {
      params.style = static_cast<yarn::KnitStyle>(style);
      rebuild();
    }

    bool sizeChanged = ImGui::SliderInt("Rows", &params.rows, 1, 60);
    sizeChanged |= ImGui::SliderInt("Stitches per row", &params.stitchesPerRow, 1, 60);
    if (sizeChanged) {
      rebuild();
      polyscope::view::resetCameraToHomeView();
    }

    if (ImGui::Checkbox("Colour rows alternately", &stripes)) rebuild();
    if (ImGui::Checkbox("Show control points", &showControlPoints)) rebuild();

    ImGui::Separator();
    ImGui::Text("One yarn, %.1f cm long", yarn.totalLength());
    ImGui::Text("%d control points (the unknowns)", static_cast<int>(yarn.controlPoints.size()));
    ImGui::Text("%d spline segments", yarn.segmentCount());

    ImGui::PopItemWidth();
  }

};

bool parseStyle(std::string_view text, yarn::KnitStyle& style) {
  if (text == "stockinette") style = yarn::KnitStyle::Stockinette;
  else if (text == "garter") style = yarn::KnitStyle::Garter;
  else if (text == "rib") style = yarn::KnitStyle::Rib2x2;
  else return false;
  return true;
}

}  // namespace

int main(int argc, char** argv) {
  Viewer viewer;
  std::string screenshot;

  for (int i = 1; i < argc; ++i) {
    const std::string_view arg = argv[i];
    const bool hasValue = i + 1 < argc;
    if (arg == "--style" && hasValue && parseStyle(argv[i + 1], viewer.params.style)) ++i;
    else if (arg == "--rows" && hasValue) viewer.params.rows = std::atoi(argv[++i]);
    else if (arg == "--stitches" && hasValue) viewer.params.stitchesPerRow = std::atoi(argv[++i]);
    else if (arg == "--stripes") viewer.stripes = true;
    else if (arg == "--control-points") viewer.showControlPoints = true;
    else if (arg == "--screenshot" && hasValue) screenshot = argv[++i];
    else {
      std::fprintf(stderr,
                   "usage: knit_viewer [--style stockinette|garter|rib] [--rows N] [--stitches N] "
                   "[--stripes] [--control-points] [--screenshot file.png]\n");
      return 2;
    }
  }

  try {
    polyscope::options::programName = "Knit yarn - initial configuration";
    polyscope::options::ssaaFactor = 2;  // smoother tube edges
    polyscope::options::groundPlaneMode = polyscope::GroundPlaneMode::ShadowOnly;
    polyscope::view::setUpDir(polyscope::UpDir::YUp);
    polyscope::init();

    viewer.rebuild();
    polyscope::view::resetCameraToHomeView();

    if (!screenshot.empty()) {
      polyscope::screenshot(screenshot, false);
      return 0;
    }

    polyscope::state::userCallback = [&viewer] { viewer.drawPanel(); };
    polyscope::show();
  } catch (const std::exception& error) {
    std::fprintf(stderr, "knit_viewer: %s\n", error.what());
    return 1;
  }
  return 0;
}
