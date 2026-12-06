#pragma once

#include "bridge_family.h"
#include <array>
#include <limits>
#include <vector>

namespace dynsys::bridge {

// A phase-independent signature for a real attracting cycle of period <= 8.
struct RealCycle {
  int period = 0, hits = 0, id = 0;
  std::array<double, 8> states{};
};
struct BasinColumn {
  double c = 0;
  int outside = 0, unresolved = 0;
  std::vector<RealCycle> cycles;
};

inline double real_slope(Family family, double z, double c) {
  switch (family) {
  case Family::Quadratic:
    return 2 * z;
  case Family::Power3:
    return 3 * z * z;
  case Family::Power4:
    return 4 * z * z * z;
  case Family::OddCubic:
    return c - 3 * z * z;
  case Family::Sine:
    return c * 3.141592653589793 * std::cos(3.141592653589793 * z);
  default:
    return std::numeric_limits<double>::quiet_NaN();
  }
}

inline double cycle_distance(const RealCycle &a, const RealCycle &b) {
  if (a.period != b.period)
    return std::numeric_limits<double>::infinity();
  double distance = 0;
  for (int k = 0; k < a.period; ++k)
    distance = std::max(distance, std::abs(a.states[k] - b.states[k]));
  return distance;
}

inline BasinColumn real_basin_column(Family family, double c, double seed_lo, double seed_hi, int seeds,
                                     int discard) {
  BasinColumn column;
  column.c = c;
  const double limit = radius_squared(family, c);
  for (int i = 0; i < seeds; ++i) {
    double z = seed_lo + (seed_hi - seed_lo) * (i + .5) / seeds;
    std::array<double, 24> last{};
    int j = 0;
    for (; j < discard + 24; ++j) {
      z = step(family, z, c).real();
      if (!(z * z <= limit))
        break;
      if (j >= discard)
        last[j - discard] = z;
    }
    if (j < discard + 24) {
      ++column.outside;
      continue;
    }

    RealCycle found;
    for (int p = 1; p <= 8; ++p) {
      bool repeats = true;
      for (int k = 24 - 2 * p; k < 24; ++k)
        if (std::abs(last[k] - last[k - p]) > 1e-7 * (1 + std::abs(last[k])))
          repeats = false;
      if (!repeats)
        continue;
      double multiplier = 1;
      for (int k = 0; k < p; ++k)
        multiplier *= real_slope(family, last[24 - p + k], c);
      if (!(std::abs(multiplier) < 1))
        continue;
      found.period = p;
      std::copy(last.end() - p, last.end(), found.states.begin());
      std::sort(found.states.begin(), found.states.begin() + p);
      break;
    }
    if (!found.period) {
      ++column.unresolved;
      continue;
    }
    auto same = std::find_if(column.cycles.begin(), column.cycles.end(),
                             [&](const auto &other) { return cycle_distance(other, found) < 1e-5; });
    if (same != column.cycles.end())
      ++same->hits;
    else {
      found.hits = 1;
      column.cycles.push_back(found);
    }
  }
  std::sort(column.cycles.begin(), column.cycles.end(),
            [](auto &a, auto &b) { return a.states[0] < b.states[0]; });
  return column;
}

// Match only adjacent samples of the same period. Match nearest pairs first
// and leave ambiguous large jumps as new IDs (IDs are display estimates).
inline void match_real_cycles(const std::vector<RealCycle> &prev, std::vector<RealCycle> &now, int &next_id,
                              double max_distance) {
  struct Pair {
    double d;
    size_t a, b;
  };
  std::vector<Pair> candidates;
  for (size_t a = 0; a < prev.size(); ++a)
    for (size_t b = 0; b < now.size(); ++b) {
      const double d = cycle_distance(prev[a], now[b]);
      if (d <= max_distance)
        candidates.push_back({d, a, b});
    }
  std::stable_sort(candidates.begin(), candidates.end(),
                   [](const Pair &a, const Pair &b) { return a.d < b.d; });
  std::vector<bool> used(prev.size());
  for (const auto &pair : candidates)
    if (!used[pair.a] && !now[pair.b].id) {
      now[pair.b].id = prev[pair.a].id;
      used[pair.a] = true;
    }
  for (auto &cycle : now)
    if (!cycle.id)
      cycle.id = ++next_id;
}
} // namespace dynsys::bridge
