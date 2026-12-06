// Exercise the application's renderer and presets without creating a GL context.
#define main dynsys_app_main
#include "../src/dynsys.cpp"
#undef main
#include <set>
#include <stdexcept>

static void check(bool passed, const char *why) {
  if (!passed)
    throw std::runtime_error(why);
}

static void load_model(AppState &app, const std::string &name) {
  for (int i = 0; i < kPresetCount; ++i) {
    if (std::string(kPresets[i].name).find(name) == std::string::npos)
      continue;
    apply_preset(app, i);
    std::string error;
    if (!compile_system(app, app.system_input, &error))
      throw std::runtime_error(error);
    frame_fractal(app);
    return;
  }
  throw std::runtime_error("Missing preset: " + name);
}

int main() {
  AppState app{};
  std::vector<uint32_t> pixels;
  for (const char *name : {"Mandelbrot/Julia", "Burning Ship", "Multibrot (z^3", "Multibrot (z^4",
                           "Newton fractal", "Logistic map", "Sine map", "Cubic map"}) {
    load_model(app, name);
    auto params = app.param_values;
    compute_fractal_image(app, 61, 43, pixels);
    check(std::set<uint32_t>(pixels.begin(), pixels.end()).size() >= 4, name);
    check(params == app.param_values, "Rendering modified the live parameters");
  }
  load_model(app, "Newton fractal");
  app.fractal_xmin = .1;
  app.fractal_xmax = .11;
  app.fractal_ymin = 0;
  app.fractal_ymax = .01;
  compute_fractal_image(app, 2, 2, pixels);
  // From 0.1 the first Newton iterate exceeds 33, then converges to +1.
  uint32_t color = pixels.front();
  app.fractal_escape_r = 64;
  compute_fractal_image(app, 2, 2, pixels);
  check(color == pixels.front() && color != 0xff101014u, "Newton basin depends on escape radius");
  load_model(app, "Logistic map");
  app.use_complex_extension = false;
  frame_fractal(app);
  compute_fractal_image(app, 61, 43, pixels);
  check(!app.fractal_uniform, "Real parameter/seed portrait is uniform");
  load_model(app, "Mandelbrot/Julia");
  app.family_columns = 3;
  app.family_discard = 12;
  app.family_keep = 4;
  app.plane_offset[0] = -1. - dynsys::bridge::center(app.bridge_family);
  app.plane_span[0] = 1;
  int observed = 0;
  sample_family_row(app, [&](auto c, auto z, int iteration) {
    if (c.real() == -1.) {
      check(z.real() == (iteration % 2 ? -1. : 0.), "Period-two coordinates disagree");
      ++observed;
    }
  });
  check(observed == app.family_keep, "Wrong number of orbit samples");
  using namespace dynsys::bridge;
  const auto left = real_basin_column(Family::OddCubic, 1.5, -1, 1, 24, 240);
  check(left.cycles.size() == 2 && !left.unresolved && !left.outside, "Missing cubic basins");
  auto previous = left.cycles;
  previous[0].id = 1;
  previous[1].id = 2;
  auto right = real_basin_column(Family::OddCubic, 1.51, -1, 1, 24, 240);
  int next = 2;
  match_real_cycles(previous, right.cycles, next, .1);
  check(right.cycles.size() == 2 && next == 2, "Neighboring basin IDs changed");
  for (size_t i = 0; i < right.cycles.size(); ++i)
    check(right.cycles[i].hits == 12 && right.cycles[i].period == 1 && right.cycles[i].id == previous[i].id,
          "Cubic basin identity or fraction is wrong");
  auto period_two = real_basin_column(Family::Quadratic, -1., -.1, .1, 12, 240);
  check(period_two.cycles.size() == 1 && period_two.cycles.front().period == 2 &&
            period_two.cycles.front().hits == 12,
        "Period-two basin classification failed");
  auto escapes = real_basin_column(Family::Quadratic, 2., -.1, .1, 12, 50);
  check(escapes.outside == 12 && escapes.cycles.empty(), "Escape classification failed");
  std::puts("Fractal renderer and orbit-cut checks passed");
}
