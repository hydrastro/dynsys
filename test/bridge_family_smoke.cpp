#include "../src/bridge_family.h"
#include <cassert>
#include <cstdio>

int main() {
  using namespace dynsys::bridge;
  assert(identify("r * x * (1 - x)", "") == Family::Quadratic);
  assert(identify("a*x-x*x*x", "") == Family::OddCubic);
  assert(identify("r*sin(3.141592653589793*x)", "") == Family::Sine);
  assert(identify("sin(x)+a*x", "") == Family::None);
  assert(identify("x*x-y*y+cx+x", "2*x*y+cy") == Family::None);
  assert(identify("x*x-y*y+cx", "2*x*y+cy") == Family::Quadratic);
  assert(identify("x*(x*x-3*y*y)+cx", "y*(3*x*x-y*y)+cy") == Family::Power3);
  assert(identify("(x*x-y*y)*(x*x-y*y)-(2*x*y)*(2*x*y)+cx", "2*(x*x-y*y)*(2*x*y)+cy") == Family::Power4);
  for (auto f : {Family::Quadratic, Family::Power3, Family::Power4}) {
    assert(!escape(f, .5, 0, 100));
    assert(escape(f, 1.1, 0, 100));
    assert(!escape(f, critical(f, 0), 0, 100));
    assert(escape(f, 0, 1, 100));
  }
  assert(step(Family::Quadratic, step(Family::Quadratic, 0, -1), -1) == Complex(0));
  const Complex z(.4, -.2), c(.8, .3);
  assert(std::abs(step(Family::OddCubic, z, c) - (c * z - std::pow(z, 3))) < 1e-12);
  assert(std::abs(step(Family::Power3, z, c) - (std::pow(z, 3) + c)) < 1e-12);
  assert(std::abs(step(Family::Power4, z, c) - (std::pow(z, 4) + c)) < 1e-12);
  assert(std::abs(step(Family::Sine, .5, .9) - Complex(.9)) < 1e-12);
  for (Family f : {Family::Quadratic, Family::Power3, Family::Power4, Family::OddCubic, Family::Sine}) {
    for (double state : {-.82, -.25, 0., .3, .71}) {
      double parameter, slope;
      if (!real_fixed_branch(f, state, parameter, slope))
        return 1;
      if (std::abs(step(f, state, parameter) - state) > 1e-12)
        return 1;
      const double h = 1e-6;
      if (std::abs((step(f, state + h, parameter) - step(f, state - h, parameter)) / (2 * h) - slope) > 1e-8)
        return 1;
    }
  }
  std::puts("Bridge family checks passed");
}
