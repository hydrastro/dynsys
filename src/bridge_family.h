#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <string>

namespace dynsys::bridge {
using Complex = std::complex<double>;
enum class Family { None = -1, Quadratic, OddCubic, Sine, Power3, Power4 };

inline std::string compact(std::string s) {
  s.erase(std::remove_if(s.begin(), s.end(), [](unsigned char ch) { return std::isspace(ch); }), s.end());
  return s;
}

// Match complete parsed right-hand sides. An unfamiliar equation can always use
// the current-system view, which executes the model directly.
inline Family identify(std::string x, std::string y) {
  x = compact(x);
  y = compact(y);
  if (y.empty()) {
    if (x == "r*x*(1-x)")
      return Family::Quadratic;
    if (x == "a*x-x*x*x")
      return Family::OddCubic;
    if (x == "r*sin(3.141592653589793*x)")
      return Family::Sine;
  }
  if (x == "x*x-y*y+cx" && y == "2*x*y+cy")
    return Family::Quadratic;
  if (x == "x*(x*x-3*y*y)+cx" && y == "y*(3*x*x-y*y)+cy")
    return Family::Power3;
  if (x == "(x*x-y*y)*(x*x-y*y)-(2*x*y)*(2*x*y)+cx" && y == "2*(x*x-y*y)*(2*x*y)+cy")
    return Family::Power4;
  return Family::None;
}

inline const char *name(Family f) {
  switch (f) {
  case Family::Quadratic:
    return "z^2 + c";
  case Family::Power3:
    return "z^3 + c";
  case Family::Power4:
    return "z^4 + c";
  case Family::OddCubic:
    return "c*z - z^3";
  case Family::Sine:
    return "c*sin(pi*z)";
  default:
    return "current system";
  }
}
inline Complex step(Family f, Complex z, Complex c) {
  switch (f) {
  case Family::OddCubic:
    return (c - z * z) * z;
  case Family::Sine:
    return c * std::sin(3.141592653589793 * z);
  case Family::Power3:
    return z * z * z + c;
  case Family::Power4: {
    auto square = z * z;
    return square * square + c;
  }
  default:
    return z * z + c;
  }
}
inline Complex critical(Family f, Complex c) {
  if (f == Family::OddCubic)
    return std::sqrt(c / 3.0); // other critical orbit is its negative
  return f == Family::Sine ? Complex(0.5) : Complex(0);
}
inline double radius_squared(Family f, Complex c) {
  // For sine this is a display cutoff, not a proof of escape.
  if (f == Family::Sine)
    return 1e6;
  if (f == Family::OddCubic)
    return std::max(4.0, std::abs(c) + 2);
  return std::max(4.0, std::norm(c));
}
inline int escape(Family f, Complex z, Complex c, int budget) {
  double limit = radius_squared(f, c);
  for (int i = 1; i <= budget; ++i) {
    z = step(f, z, c);
    if (!(std::norm(z) <= limit))
      return i;
  }
  return 0;
}
// Parameterize nontrivial real fixed points by their state. The odd
// cubic and sine families also have a z=0 branch at every parameter.
inline bool real_fixed_branch(Family f, double z, double &c, double &multiplier) {
  switch (f) {
  case Family::Quadratic:
    c = z - z * z;
    multiplier = 2 * z;
    break;
  case Family::Power3:
    c = z - z * z * z;
    multiplier = 3 * z * z;
    break;
  case Family::Power4:
    c = z - z * z * z * z;
    multiplier = 4 * z * z * z;
    break;
  case Family::OddCubic:
    c = 1 + z * z;
    multiplier = 1 - 2 * z * z;
    break;
  case Family::Sine: {
    constexpr double pi = 3.141592653589793;
    const double sn = std::sin(pi * z);
    if (z != 0 && std::abs(sn) < 1e-14)
      return false;
    c = z == 0 ? 1 / pi : z / sn;
    multiplier = c * pi * std::cos(pi * z);
    break;
  }
  default:
    return false;
  }
  return std::isfinite(c) && std::isfinite(multiplier);
}

inline double center(Family f) {
  if (f == Family::Quadratic)
    return -0.65;
  if (f == Family::OddCubic)
    return 1.5;
  if (f == Family::Sine)
    return 0.6;
  return 0;
}
} // namespace dynsys::bridge
