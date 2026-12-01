#include "fixed_point.h"
#include <cassert>

int main() {
  using namespace dynsys::analysis;
  auto logistic = [](double r, const Coordinates &x, Coordinates &out) {
    out[0] = r * x[0] * (1 - x[0]);
    return true;
  };
  auto branch = trace_map(logistic, 2.7, {.7}, 2, 3.8);
  assert(branch.points.size() > 310 && branch.flips.size() == 1);
  for (auto &s : branch.points) {
    assert(std::abs(s.x[0] - (1 - 1 / s.p)) < 1e-8);
    assert(std::abs(s.radius - std::abs(2 - s.p)) < 1e-8);
  }
  auto flip = branch.flips[0];
  assert(std::abs(flip.p - 3) < 1e-8);
  auto pairs = doubled_branch(logistic, flip, 2, 3.8);
  assert(pairs.size() > 140);
  for (auto &s : pairs) {
    Coordinates v(1);
    logistic(s.p, {s.x[0]}, v);
    assert(std::abs(v[0] - s.x[1]) < 1e-8);
    logistic(s.p, v, v);
    assert(std::abs(v[0] - s.x[0]) < 1e-8);
  }
  auto henon = [](const Coordinates &s, Coordinates &o) {
    o = {1 - 1.4 * s[0] * s[0] + s[1], .3 * s[0]};
    return true;
  };
  auto fp = correct_fixed(henon, {.6, .2}, true);
  assert(fp.converged && fp.residual < 1e-10);
  assert(std::abs(fp.jacobian[0] + 2.8 * fp.x[0]) < 1e-9);
  // x^2+1 has no real zero. A small or singular correction cannot certify it.
  auto fail = correct_fixed(
      [](const Coordinates &v, Coordinates &o) {
        o[0] = v[0] * v[0] + 1;
        return true;
      },
      {1.}, false);
  assert(!fail.converged);
  // Newton alternates between 0 and 1 until the iteration budget runs out.
  auto cycling = correct_fixed([](const Coordinates &v, Coordinates &o) {
    o[0] = v[0] * v[0] * v[0] - 2 * v[0] + 2;
    return true;
  }, {0.0}, false);
  assert(!cycling.converged && cycling.residual > .9);
}
