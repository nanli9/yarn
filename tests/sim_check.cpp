// Checks of the simulation structure. The real energies (bending, contact) are
// still placeholders that return zero, so what is checked here is everything
// around them:
//
//   1. Newton finds the minimum of two small functions that have nothing to do
//      with yarn,
//   2. the yarn's mass matrix is symmetric, weighs what the yarn weighs, and
//      matches a value known in closed form,
//   3. the incremental potential's gradient and Hessian agree with central
//      differences, with a small real energy term plugged in,
//   4. energy terms are summed,
//   5. a backward Euler step with only the placeholder energies is exact free
//      flight, with and without gravity,
//   6. pinned control points stay put while the rest of the yarn moves.

#include "yarn/energies/bending_energy.hpp"
#include "yarn/energies/contact_energy.hpp"
#include "yarn/energies/energy_term.hpp"
#include "yarn/integrators/backward_euler.hpp"
#include "yarn/knit.hpp"
#include "yarn/models/yarn_system.hpp"
#include "yarn/solvers/cholesky.hpp"
#include "yarn/solvers/line_search.hpp"
#include "yarn/solvers/newton.hpp"
#include "yarn/state/mechanical_state.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <random>
#include <string>
#include <vector>

namespace {

using yarn::Index;
using yarn::SparseMatrix;
using yarn::Triplet;
using yarn::Vec3;
using yarn::VecX;

int failures = 0;

void report(bool ok, const std::string& what, const std::string& detail = "") {
  std::printf("%s  %s%s%s\n", ok ? "PASS" : "FAIL", what.c_str(), detail.empty() ? "" : "  -- ",
              detail.c_str());
  if (!ok) ++failures;
}

std::string number(double value) {
  char text[64];
  std::snprintf(text, sizeof(text), "%.3g", value);
  return text;
}

std::shared_ptr<yarn::solvers::Newton> makeNewton(Index maxIterations = 32) {
  yarn::solvers::NewtonOptions options;
  options.maxIterations = maxIterations;
  return std::make_shared<yarn::solvers::Newton>(
      std::make_shared<yarn::solvers::CholeskySolver>(),
      std::make_shared<yarn::solvers::BacktrackingLineSearch>(), options);
}

// ---------------------------------------------------------------------------
// 1. Newton on functions that are not yarn
// ---------------------------------------------------------------------------

// quartic / 4 * sum x_i^4  +  1/2 x^T A x  -  b . x, with A tridiagonal and
// positive definite. With quartic = 0 it is a quadratic bowl.
class Bowl final : public yarn::solvers::Objective {
 public:
  Bowl(Index size, double quartic) : quartic_(quartic), a_(size, size), b_(size) {
    std::vector<Triplet> entries;
    for (int i = 0; i < size; ++i) {
      entries.emplace_back(i, i, 4.0);
      if (i + 1 < size) {
        entries.emplace_back(i, i + 1, -1.0);
        entries.emplace_back(i + 1, i, -1.0);
      }
      b_[i] = 1.0 + 0.5 * i;
    }
    a_.setFromTriplets(entries.begin(), entries.end());
  }

  Index dofs() const override { return b_.size(); }
  double value(const VecX& x) const override {
    return 0.25 * quartic_ * x.array().pow(4).sum() + 0.5 * x.dot(a_ * x) - b_.dot(x);
  }
  void gradient(const VecX& x, VecX& gradient) const override {
    gradient = quartic_ * x.array().cube().matrix() + a_ * x - b_;
  }
  const SparseMatrix& hessian(const VecX& x) override {
    hessian_ = a_;
    for (int i = 0; i < x.size(); ++i) hessian_.coeffRef(i, i) += 3.0 * quartic_ * x[i] * x[i];
    return hessian_;
  }

 private:
  double quartic_;
  SparseMatrix a_;
  VecX b_;
  SparseMatrix hessian_;
};

void checkNewton() {
  const auto newton = makeNewton();

  Bowl quadratic(6, 0.0);
  VecX x = VecX::Constant(6, 3.0);
  yarn::solvers::SolveResult result = newton->solve(quadratic, x);
  VecX g(6);
  quadratic.gradient(x, g);
  report(result.converged && result.iterations == 1 && g.cwiseAbs().maxCoeff() < 1e-10,
         "newton: quadratic bowl solved in one step",
         "iterations " + std::to_string(result.iterations) + ", gradient " +
             number(g.cwiseAbs().maxCoeff()));

  Bowl quartic(6, 2.0);
  x = VecX::Constant(6, 3.0);
  result = newton->solve(quartic, x);
  quartic.gradient(x, g);
  report(result.converged && g.cwiseAbs().maxCoeff() < 1e-6,
         "newton: non-quadratic function minimised",
         "iterations " + std::to_string(result.iterations) + ", gradient " +
             number(g.cwiseAbs().maxCoeff()));
}

// ---------------------------------------------------------------------------
// A small real energy, used only here
// ---------------------------------------------------------------------------

// A spring between each control point and the next:
//
//     sum over k of  stiffness / 4 * (|q_{k+1} - q_k|^2 - length^2)^2
//
// Not part of the yarn model. It stands in for the placeholder energies so the
// code that sums terms, and Newton behind it, are checked on something that is
// not zero.
class ToySprings final : public yarn::energies::EnergyTerm {
 public:
  ToySprings(double stiffness, double length) : stiffness_(stiffness), length_(length) {}

  std::string name() const override { return "toy springs"; }

  double value(const VecX& q) const override {
    double energy = 0.0;
    for (Index k = 0; k + 1 < q.size() / 3; ++k) {
      const Vec3 d = q.segment<3>(3 * (k + 1)) - q.segment<3>(3 * k);
      const double s = d.squaredNorm() - length_ * length_;
      energy += 0.25 * stiffness_ * s * s;
    }
    return energy;
  }

  void addGradient(const VecX& q, VecX& gradient) const override {
    for (Index k = 0; k + 1 < q.size() / 3; ++k) {
      const Vec3 d = q.segment<3>(3 * (k + 1)) - q.segment<3>(3 * k);
      const double s = d.squaredNorm() - length_ * length_;
      const Vec3 force = stiffness_ * s * d;
      gradient.segment<3>(3 * (k + 1)) += force;
      gradient.segment<3>(3 * k) -= force;
    }
  }

  void addHessian(const VecX& q, bool projectSpd, std::vector<Triplet>& triplets) const override {
    for (Index k = 0; k + 1 < q.size() / 3; ++k) {
      const Vec3 d = q.segment<3>(3 * (k + 1)) - q.segment<3>(3 * k);
      const double s = d.squaredNorm() - length_ * length_;
      // With respect to d the Hessian is stiffness * (s I + 2 d d^T): eigenvalue
      // s + 2 |d|^2 along d and s across it. Projecting clamps both at zero.
      double along = s + 2.0 * d.squaredNorm();
      double across = s;
      if (projectSpd) {
        along = std::max(along, 0.0);
        across = std::max(across, 0.0);
      }
      Eigen::Matrix3d block = across * Eigen::Matrix3d::Identity();
      if (d.squaredNorm() > 0) block += (along - across) * d * d.transpose() / d.squaredNorm();
      block *= stiffness_;

      const int a = static_cast<int>(3 * k);
      const int b = a + 3;
      for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
          triplets.emplace_back(a + r, a + c, block(r, c));
          triplets.emplace_back(b + r, b + c, block(r, c));
          triplets.emplace_back(a + r, b + c, -block(r, c));
          triplets.emplace_back(b + r, a + c, -block(r, c));
        }
      }
    }
  }

 private:
  double stiffness_;
  double length_;
};

// ---------------------------------------------------------------------------
// The yarn used by the checks below
// ---------------------------------------------------------------------------

constexpr double kMassPerLength = 0.006;  // g/cm, paper table 1
constexpr double kBendStiffness = 5.0;    // paper table 1; unused by the placeholder
constexpr double kContactStiffness = 3250.0;

yarn::Yarn smallYarn() {
  yarn::KnitParams params;
  params.rows = 2;
  params.stitchesPerRow = 3;
  return yarn::buildKnitYarn(params);
}

// The system as it will be assembled for a real run: mass, plus the two
// energies of the paper (placeholders for now).
yarn::models::YarnSystem makeSystem(const yarn::Yarn& y) {
  yarn::models::YarnSystem system(y, kMassPerLength);
  system.addEnergy(std::make_shared<yarn::energies::BendingEnergy>(y.restLength, kBendStiffness));
  system.addEnergy(std::make_shared<yarn::energies::ContactEnergy>(y.restLength, y.radius,
                                                                   kContactStiffness));
  return system;
}

VecX randomVector(Index size, double scale, unsigned seed) {
  std::mt19937 generator(seed);
  std::uniform_real_distribution<double> uniform(-scale, scale);
  VecX v(size);
  for (Index i = 0; i < size; ++i) v[i] = uniform(generator);
  return v;
}

// ---------------------------------------------------------------------------
// 2. Mass matrix
// ---------------------------------------------------------------------------

void checkMass() {
  const yarn::Yarn y = smallYarn();
  const yarn::models::YarnSystem system = makeSystem(y);
  const SparseMatrix& m = system.mass();

  const SparseMatrix transposed = m.transpose();
  const double asymmetry = (m - transposed).norm();
  report(asymmetry < 1e-14, "mass: symmetric", "difference " + number(asymmetry));

  // The weights of a segment add up to 1, so all entries together are three
  // times the yarn's mass (once each for x, y and z).
  const double expected = 3.0 * kMassPerLength * y.totalLength();
  const double total = m.sum();
  report(std::abs(total - expected) < 1e-12 * expected, "mass: adds up to the yarn's mass",
         number(total / 3.0) + " g for " + number(y.totalLength()) + " cm of yarn");

  // Control point 0 only touches segment 0, with weight (1 - u)^3 / 6, and the
  // integral of that squared is 1 / 252.
  const double corner = kMassPerLength * y.restLength[0] / 252.0;
  report(std::abs(m.coeff(0, 0) - corner) < 1e-14 * corner, "mass: first entry matches closed form",
         number(m.coeff(0, 0)) + " against " + number(corner));

  // The whole matrix again, by a different route: the integral of
  // m(s) b_k(s) b_l(s) taken numerically, segment by segment, with Gauss's
  // 4-point rule (exact for the degree-6 product of two cubic weights).
  const double gaussPoint[4] = {0.5 - 0.5 * 0.8611363115940526, 0.5 - 0.5 * 0.3399810435848563,
                                0.5 + 0.5 * 0.3399810435848563, 0.5 + 0.5 * 0.8611363115940526};
  const double gaussWeight[4] = {0.5 * 0.3478548451374538, 0.5 * 0.6521451548625461,
                                 0.5 * 0.6521451548625461, 0.5 * 0.3478548451374538};
  const int points = system.controlPointCount();
  Eigen::MatrixXd reference = Eigen::MatrixXd::Zero(points, points);
  for (int i = 0; i < y.segmentCount(); ++i) {
    for (int g = 0; g < 4; ++g) {
      const std::array<double, 4> w = yarn::bsplineWeights(gaussPoint[g]);
      for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
          reference(i + a, i + b) += kMassPerLength * y.restLength[static_cast<std::size_t>(i)] *
                                     gaussWeight[g] * w[static_cast<std::size_t>(a)] *
                                     w[static_cast<std::size_t>(b)];
        }
      }
    }
  }
  const Eigen::MatrixXd dense = Eigen::MatrixXd(m);
  double worst = 0.0;
  for (int k = 0; k < points; ++k) {
    for (int l = 0; l < points; ++l) {
      for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
          const double expectedEntry = r == c ? reference(k, l) : 0.0;
          worst = std::max(worst, std::abs(dense(3 * k + r, 3 * l + c) - expectedEntry));
        }
      }
    }
  }
  report(worst < 1e-15, "mass: every entry matches the integral taken numerically",
         "largest difference " + number(worst) + " g");
}

// ---------------------------------------------------------------------------
// 3. Incremental potential against central differences
// ---------------------------------------------------------------------------

void checkIncrementalPotential() {
  const yarn::Yarn y = smallYarn();
  yarn::models::YarnSystem system = makeSystem(y);
  system.addEnergy(std::make_shared<ToySprings>(100.0, 0.2));

  const Index n = system.dofs();
  const double dt = 0.01;
  const VecX predicted = system.restPositions() + randomVector(n, 0.05, 1);
  const VecX force = system.uniformLoad(Vec3(0.0, -981.0, 0.0));
  // Away from the predicted point, or the inertia term contributes nothing and
  // its sign would go unchecked.
  const VecX x = system.restPositions() + randomVector(n, 0.05, 2);

  // No projection: the exact Hessian is what central differences measure.
  yarn::integrators::IncrementalPotential problem(system, predicted, force, dt, false);

  const double eps = 1e-5;
  VecX gradient(n);
  problem.gradient(x, gradient);
  const Eigen::MatrixXd hessian = Eigen::MatrixXd(problem.hessian(x));

  double gradientError = 0.0;
  double hessianError = 0.0;
  VecX plus(n);
  VecX minus(n);
  VecX moved = x;
  for (Index i = 0; i < n; ++i) {
    moved[i] = x[i] + eps;
    const double valuePlus = problem.value(moved);
    problem.gradient(moved, plus);
    moved[i] = x[i] - eps;
    const double valueMinus = problem.value(moved);
    problem.gradient(moved, minus);
    moved[i] = x[i];

    gradientError = std::max(gradientError,
                             std::abs((valuePlus - valueMinus) / (2.0 * eps) - gradient[i]));
    hessianError = std::max(
        hessianError, ((plus - minus) / (2.0 * eps) - hessian.col(i)).cwiseAbs().maxCoeff());
  }
  const double gradientScale = gradient.cwiseAbs().maxCoeff();
  const double hessianScale = hessian.cwiseAbs().maxCoeff();
  report(gradientError < 1e-6 * gradientScale, "incremental potential: gradient matches differences",
         "error " + number(gradientError) + " on a gradient of size " + number(gradientScale));
  report(hessianError < 1e-6 * hessianScale, "incremental potential: Hessian matches differences",
         "error " + number(hessianError) + " on a Hessian of size " + number(hessianScale));
}

// ---------------------------------------------------------------------------
// 4. Energy terms are summed
// ---------------------------------------------------------------------------

void checkTermsAreSummed() {
  const yarn::Yarn y = smallYarn();
  yarn::models::YarnSystem system = makeSystem(y);
  const VecX q = system.restPositions();

  report(system.potentialEnergy(q) == 0.0, "terms: the placeholder energies are zero for now");

  const auto springs = std::make_shared<ToySprings>(100.0, 0.2);
  const double one = springs->value(q);
  system.addEnergy(springs);
  const double withOne = system.potentialEnergy(q);
  system.addEnergy(springs);
  const double withTwo = system.potentialEnergy(q);
  report(one > 0 && withOne == one && std::abs(withTwo - 2.0 * one) < 1e-12 * one,
         "terms: an added term is added to the total",
         number(one) + ", then " + number(withTwo) + " with it added twice");
}

// ---------------------------------------------------------------------------
// 5. Free flight
// ---------------------------------------------------------------------------

void checkFreeFlight(yarn::integrators::InitialGuess start, const char* startName) {
  const yarn::Yarn y = smallYarn();
  yarn::models::YarnSystem system = makeSystem(y);
  const Index n = system.dofs();
  const double dt = 0.01;
  const int steps = 3;

  yarn::integrators::BackwardEulerOptions options;
  options.start = start;

  // No load: every control point keeps its velocity.
  {
    yarn::integrators::BackwardEuler integrator(makeNewton(), options);
    yarn::state::MechanicalState state;
    state.x = system.restPositions();
    state.v = VecX(n);
    for (Index k = 0; k < n / 3; ++k) state.v.segment<3>(3 * k) = Vec3(1.0, 2.0, 3.0);
    const VecX velocity = state.v;

    bool converged = true;
    for (int s = 0; s < steps; ++s) {
      integrator.step(system, state, dt, VecX());
      converged = converged && integrator.lastResult().converged;
    }
    const double positionError =
        (state.x - (system.restPositions() + steps * dt * velocity)).cwiseAbs().maxCoeff();
    const double velocityError = (state.v - velocity).cwiseAbs().maxCoeff();
    report(converged && positionError < 1e-9 && velocityError < 1e-9,
           std::string("free flight, no load, start ") + startName,
           "position error " + number(positionError) + ", velocity error " +
               number(velocityError));
  }

  // Gravity from rest: v grows by dt * g each step, exactly, for backward Euler.
  {
    yarn::integrators::BackwardEuler integrator(makeNewton(), options);
    const Vec3 gravity(0.0, -981.0, 0.0);
    const VecX load = system.uniformLoad(gravity);
    yarn::state::MechanicalState state;
    state.x = system.restPositions();
    state.v = VecX::Zero(n);

    bool converged = true;
    for (int s = 0; s < steps; ++s) {
      integrator.step(system, state, dt, load);
      converged = converged && integrator.lastResult().converged;
    }
    double positionError = 0.0;
    double velocityError = 0.0;
    const Vec3 drop = dt * dt * gravity * (steps * (steps + 1) / 2.0);
    for (Index k = 0; k < n / 3; ++k) {
      const Vec3 expected = system.restPositions().segment<3>(3 * k) + drop;
      positionError =
          std::max(positionError, (state.x.segment<3>(3 * k) - expected).cwiseAbs().maxCoeff());
      velocityError = std::max(
          velocityError, (state.v.segment<3>(3 * k) - steps * dt * gravity).cwiseAbs().maxCoeff());
    }
    report(converged && positionError < 1e-9 && velocityError < 1e-7,
           std::string("free fall under gravity, start ") + startName,
           "position error " + number(positionError) + ", velocity error " +
               number(velocityError));
  }
}

// ---------------------------------------------------------------------------
// 6. Pins
// ---------------------------------------------------------------------------

void checkPins() {
  const yarn::Yarn y = smallYarn();
  yarn::models::YarnSystem system = makeSystem(y);
  system.addEnergy(std::make_shared<ToySprings>(100.0, 0.2));
  const int last = system.controlPointCount() - 1;
  system.fixControlPoint(0);
  system.fixControlPoint(last);

  const Index n = system.dofs();
  const double dt = 0.01;
  const VecX load = system.uniformLoad(Vec3(0.0, -981.0, 0.0));

  yarn::integrators::BackwardEuler integrator(makeNewton(100));
  yarn::state::MechanicalState state;
  state.x = system.restPositions();
  state.v = VecX::Zero(n);

  bool converged = true;
  Index mostIterations = 0;
  for (int s = 0; s < 5; ++s) {
    integrator.step(system, state, dt, load);
    converged = converged && integrator.lastResult().converged;
    mostIterations = std::max(mostIterations, integrator.lastResult().iterations);
  }

  const VecX moved = state.x - system.restPositions();
  const double pinDrift = std::max(moved.segment<3>(0).cwiseAbs().maxCoeff(),
                                   moved.segment<3>(3 * last).cwiseAbs().maxCoeff());
  const double freeMotion = moved.cwiseAbs().maxCoeff();
  report(converged && state.x.allFinite(), "pinned yarn with springs and gravity: every step converged",
         "at most " + std::to_string(mostIterations) + " Newton iterations per step");
  report(pinDrift == 0.0 && freeMotion > 1e-3, "pinned control points stay put, the rest moves",
         "pins moved " + number(pinDrift) + " cm, the rest up to " + number(freeMotion) + " cm");
}

}  // namespace

int main() {
  checkNewton();
  checkMass();
  checkIncrementalPotential();
  checkTermsAreSummed();
  checkFreeFlight(yarn::integrators::InitialGuess::Previous, "previous");
  checkFreeFlight(yarn::integrators::InitialGuess::InertialAndAcceleration,
                  "inertial and acceleration");
  checkPins();

  std::printf("\n%s\n", failures == 0 ? "ALL PASS" : "SOME CHECKS FAILED");
  return failures == 0 ? 0 : 1;
}
