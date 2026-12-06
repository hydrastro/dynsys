#pragma once

#include "real_basins.h"

namespace dynsys::bridge {

struct CyclePoint {
  double c = 0, x = 0, residual = 0, multiplier = 1, dc = 0;
  std::array<double, 8> states{};
};

inline CyclePoint cycle_equation(Family f, int period, double c, double x) {
  CyclePoint q;
  q.c = c;
  q.x = x;
  double z = x;
  for (int j = 0; j < period; ++j) {
    q.states[j] = z;
    const double slope = real_slope(f, z, c);
    const double partial = f == Family::OddCubic ? z
                           : f == Family::Sine   ? std::sin(3.141592653589793 * z)
                                                 : 1.;
    q.dc = slope * q.dc + partial;
    q.multiplier *= slope;
    z = step(f, z, c).real();
  }
  q.residual = z - x;
  return q;
}

inline bool primitive_cycle(const CyclePoint &q, int p) {
  if (!std::isfinite(q.dc) || !std::isfinite(q.multiplier) ||
      !(std::abs(q.residual) <= 1e-10 * (1 + std::abs(q.x))))
    return false;
  for (int j = 1; j < p; ++j)
    if (p % j == 0 && std::abs(q.states[j] - q.x) < 1e-6 * (1 + std::abs(q.x)))
      return false;
  return true;
}

inline bool cycle_seed(Family f, int p, double c, double x, CyclePoint &q) {
  // First try the supplied phase point, including seeds on repelling cycles.
  // A settled orbit is a second initial guess for attracting cycles.
  for (int attempt = 0; attempt < 2; ++attempt) {
    double z = x;
    if (attempt)
      for (int j = 0; j < 400 && std::isfinite(z); ++j)
        z = step(f, z, c).real();
    for (int k = 0; k < 32 && std::isfinite(z); ++k) {
      q = cycle_equation(f, p, c, z);
      if (primitive_cycle(q, p))
        return true;
      if (!std::isfinite(q.residual) || std::abs(q.multiplier - 1) < 1e-12)
        break;
      double delta = q.residual / (q.multiplier - 1);
      int shrink = 0;
      while (shrink < 10 && !(std::abs(cycle_equation(f, p, c, z - delta).residual) < std::abs(q.residual))) {
        delta *= .5;
        ++shrink;
      }
      if (shrink == 10)
        break;
      z -= delta;
    }
  }
  return false;
}

struct PeriodicBranch {
  int period = 0;
  std::vector<CyclePoint> points;
};

// Trace F(c,x)=f_c^p(x)-x=0 in both directions. The second equation confines
// each Newton correction to the normal at the predictor, including at folds.
inline PeriodicBranch trace_periodic(Family f, int p, double c, double x, double cmin, double cmax) {
  PeriodicBranch branch;
  CyclePoint seed;
  if (f == Family::None || p < 2 || p > 8 || !(cmin < cmax && c >= cmin && c <= cmax) ||
      !cycle_seed(f, p, c, x, seed))
    return branch;
  branch.period = p;
  const double max_step = std::min(.015, (cmax - cmin) / 200);
  for (int direction : {-1, 1}) {
    CyclePoint q = seed;
    double prev_c = 0, prev_x = 0, h = max_step;
    for (int i = 0; i < 2400; ++i) {
      const double norm = std::hypot(q.multiplier - 1, q.dc);
      if (!(norm > 1e-10) || !std::isfinite(norm))
        break;
      double tc = (q.multiplier - 1) / norm, tx = -q.dc / norm;
      if ((!i && direction < 0) || (i && tc * prev_c + tx * prev_x < 0)) {
        tc = -tc;
        tx = -tx;
      }
      bool accepted = false;
      while (h >= max_step / 128 && !accepted) {
        const double pc = q.c + h * tc, px = q.x + h * tx;
        double nc = pc, nx = px;
        for (int k = 0; k < 12; ++k) {
          auto next = cycle_equation(f, p, nc, nx);
          const double along = (nc - pc) * tc + (nx - px) * tx;
          if (std::abs(along) < 1e-10 && primitive_cycle(next, p)) {
            if (nc < cmin || nc > cmax)
              break;
            // Keep the corrector on the local sheet.
            if (std::hypot(nc - pc, nx - px) > h * .5)
              break;
            // The order of distinct real cycle states cannot change along
            // a primitive branch unless two phases collide (period drops).
            bool collision = false;
            for (int a = 0; a < p; ++a)
              for (int b = 0; b < a; ++b)
                if ((q.states[a] < q.states[b]) != (next.states[a] < next.states[b]))
                  collision = true;
            if (collision)
              break;
            q = next;
            accepted = true;
            break;
          }
          const double det = next.dc * tx - (next.multiplier - 1) * tc;
          if (!std::isfinite(det) || std::abs(det) < 1e-12)
            break;
          nc += (-next.residual * tx + (next.multiplier - 1) * along) / det;
          nx += (next.residual * tc - next.dc * along) / det;
          if (!(std::hypot(nc - pc, nx - px) <= h))
            break;
        }
        if (!accepted)
          h *= .5;
      }
      if (!accepted)
        break;
      branch.points.push_back(q);
      prev_c = tc;
      prev_x = tx;
      h = std::min(max_step, h * 1.3);
      if (i > 12 && std::hypot(q.x - seed.x, q.c - seed.c) < h * .55)
        break;
    }
    if (direction < 0) {
      std::reverse(branch.points.begin(), branch.points.end());
      branch.points.push_back(seed);
    }
  }
  return branch;
}
// Locate a flip of the computable branch by interpolating the multiplier.
struct FlipSeed {
  double c, x, unstable_direction;
};
inline bool branch_flip(const PeriodicBranch &branch, FlipSeed &flip) {
  for (size_t i = 1; i < branch.points.size(); ++i) {
    const auto &a = branch.points[i - 1], &b = branch.points[i];
    if ((a.multiplier + 1) * (b.multiplier + 1) > 0 || a.multiplier == b.multiplier)
      continue;
    const double t = (-1 - a.multiplier) / (b.multiplier - a.multiplier);
    flip.c = a.c + t * (b.c - a.c);
    flip.x = a.x + t * (b.x - a.x);
    flip.unstable_direction = ((b.c - a.c) * (a.multiplier - b.multiplier) >= 0) ? 1 : -1;
    return true;
  }
  return false;
}

inline PeriodicBranch doubled_branch(Family f, const PeriodicBranch &parent, double lo, double hi,
                                     double &seed_c, double &seed_x) {
  FlipSeed flip{};
  if (parent.period < 2 || 2 * parent.period > 8 || !branch_flip(parent, flip))
    return {};
  const auto near = cycle_equation(f, parent.period, flip.c, flip.x);
  for (double dc : {.0002, .001, .004})
    for (double sign : {flip.unstable_direction, -flip.unstable_direction}) {
      const double c = flip.c + sign * dc;
      if (c < lo || c > hi)
        continue;
      for (double offset : {.5, -.5, 1.5, -1.5, 3., -3.}) {
        CyclePoint q;
        if (!cycle_seed(f, 2 * parent.period, c, flip.x + offset * std::sqrt(dc), q))
          continue;
        bool local = true;
        for (int j = 0; j < 2 * parent.period; ++j) {
          double distance = std::numeric_limits<double>::infinity();
          for (int k = 0; k < parent.period; ++k)
            distance = std::min(distance, std::abs(q.states[j] - near.states[k]));
          if (distance > 6 * std::sqrt(dc))
            local = false;
        }
        if (!local)
          continue;
        auto result = trace_periodic(f, 2 * parent.period, c, q.x, lo, hi);
        if (result.points.size() > 1) {
          seed_c = c;
          seed_x = q.x;
          return result;
        }
      }
    }
  return {};
}

} // namespace dynsys::bridge
