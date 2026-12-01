#pragma once
#include "analysis.h"
#include <algorithm>
#include <cmath>

namespace dynsys::analysis {
using Coordinates = std::vector<double>;
struct FixedSolution {
  Coordinates x, jacobian;
  double residual = 0;
  bool converged = false;
};

// For a map correct F(x)-x, but return DF for the multiplier calculation.
// Always test the residual and compute the Jacobian at the point returned.
template <class Evaluate> FixedSolution correct_fixed(Evaluate evaluate, Coordinates seed, bool map) {
  FixedSolution r;
  r.x = std::move(seed);
  const size_t n = r.x.size();
  if (!n)
    return r;
  Coordinates f(n), plus(n), minus(n), delta;
  for (int iteration = 0; iteration <= 40; ++iteration) {
    if (!evaluate(r.x, f))
      return r;
    r.residual = 0;
    for (size_t i = 0; i < n; ++i) {
      if (map)
        f[i] -= r.x[i];
      r.residual = std::hypot(r.residual, f[i]);
    }
    if (!std::isfinite(r.residual))
      return r;
    r.jacobian.resize(n * n);
    for (size_t j = 0; j < n; ++j) {
      const double h = 1e-5 * std::max(1., std::abs(r.x[j]));
      auto probe = r.x;
      probe[j] += h;
      if (!evaluate(probe, plus))
        return r;
      probe[j] = r.x[j] - h;
      if (!evaluate(probe, minus))
        return r;
      for (size_t i = 0; i < n; ++i) {
        double d = (plus[i] - minus[i]) / (2 * h);
        if (!std::isfinite(d))
          return r;
        r.jacobian[i * n + j] = d;
      }
    }
    if (r.residual < 1e-10) {
      r.converged = true;
      return r;
    }
    if (iteration == 40)
      break;
    auto matrix = r.jacobian;
    for (size_t i = 0; i < n; ++i) {
      if (map)
        matrix[i * n + i] -= 1;
      f[i] = -f[i];
    }
    if (!solve_linear(matrix, f, &delta))
      break;
    for (size_t i = 0; i < n; ++i)
      r.x[i] += delta[i];
  }
  return r;
}

struct MapSample {
  double p;
  Coordinates x;
  double radius;
};
struct FlipPoint {
  double p, x, multiplier;
};
struct MapBranch {
  std::vector<MapSample> points;
  std::vector<FlipPoint> flips;
  std::vector<MapSample> pairs;
};

// Natural-parameter continuation in both directions from the selected root.
template <class Evaluate>
MapBranch trace_map(Evaluate map, double pseed, Coordinates seed, double lo, double hi) {
  MapBranch branch;
  if (!(hi > lo) || seed.empty())
    return branch;
  pseed = std::clamp(pseed, lo, hi);
  auto root = [&](double p, Coordinates x) {
    return correct_fixed([&](auto &v, auto &out) { return map(p, v, out); }, std::move(x), true);
  };
  auto start = root(pseed, seed);
  if (!start.converged)
    return branch;
  for (double end : {lo, hi}) {
    auto x = start.x, prev = x;
    double last = pseed, last_mu = start.jacobian[0];
    int count = std::max(1, (int)std::ceil(320 * std::abs(end - pseed) / (hi - lo)));
    for (int k = 0; k <= count; ++k) {
      double p = pseed + (end - pseed) * k / count;
      auto guess = x;
      for (size_t j = 0; j < x.size(); ++j)
        guess[j] += x[j] - prev[j];
      auto pt = root(p, guess);
      if (!pt.converged)
        break;
      double radius = 0;
      if (x.size() == 1)
        radius = std::abs(pt.jacobian[0]);
      else {
        std::vector<Complex> ev;
        if (!eigenvalues(pt.jacobian, x.size(), &ev))
          break;
        for (auto m : ev)
          radius = std::max(radius, std::abs(m));
      }
      branch.points.push_back({p, pt.x, radius});
      const double mu = pt.jacobian[0];
      if (k && x.size() == 1 && (last_mu + 1) * (mu + 1) <= 0 && last_mu != mu) {
        double a = last, b = p;
        auto event = pt;
        for (int i = 0; i < 32; ++i) {
          double mid = (a + b) / 2;
          event = root(mid, pt.x);
          if (!event.converged)
            break;
          if ((last_mu + 1) * (event.jacobian[0] + 1) > 0)
            a = mid;
          else
            b = mid;
        }
        if (event.converged)
          branch.flips.push_back({(a + b) / 2, event.x[0], event.jacobian[0]});
      }
      prev = x;
      x = pt.x;
      last = p;
      last_mu = mu;
    }
  }
  std::sort(branch.points.begin(), branch.points.end(), [](auto &a, auto &b) { return a.p < b.p; });
  return branch;
}

// Follow a nontrivial root of F²(x)-x near a scalar flip. Deflating the
// fixed-point factor keeps the iteration from falling back onto the parent.
template <class Evaluate>
std::vector<MapSample> doubled_branch(Evaluate map, FlipPoint flip, double lo, double hi) {
  std::vector<MapSample> out;
  for (double end : {lo, hi}) {
    double x = flip.x;
    for (int k = 1; k <= 160; ++k) {
      const double p = flip.p + (end - flip.p) * k / 160;
      if (k == 1)
        x += 0.1 * std::sqrt(std::abs(end - flip.p));
      auto deflated = [&](const Coordinates &v, Coordinates &out) {
        Coordinates y(1), z(1);
        if (!map(p, v, y) || !map(p, y, z) || std::abs(y[0] - v[0]) < 1e-11)
          return false;
        out[0] = (z[0] - v[0]) / (y[0] - v[0]);
        return true;
      };
      auto r = correct_fixed(deflated, {x}, false);
      Coordinates y(1), z(1);
      if (!r.converged || !map(p, r.x, y) || !map(p, y, z) || std::abs(y[0] - r.x[0]) < 1e-6 ||
          std::abs(z[0] - r.x[0]) > 1e-8)
        break;
      x = r.x[0];
      out.push_back({p, {std::min(x, y[0]), std::max(x, y[0])}, 0});
    }
  }
  return out;
}
} // namespace dynsys::analysis
