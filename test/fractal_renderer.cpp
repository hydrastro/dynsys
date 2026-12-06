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
  load_model(app, "Sine map");
  check(app.bif_start == 0 && app.bif_end == 1, "Sine inherited the logistic range");
  app.use_complex_extension = false;
  frame_fractal(app);
  app.color_bounded_orbits = false;
  compute_fractal_image(app, 61, 43, pixels);
  check(app.fractal_uniform, "Sine orbit should be bounded throughout this real sweep");
  app.color_bounded_orbits = true;
  compute_fractal_image(app, 61, 43, pixels);
  check(std::set<uint32_t>(pixels.begin(), pixels.end()).size() > 15, "Sine late means are missing");
  app.use_complex_extension = true;
  app.bridge_mode = AppState::BridgeMode::Classic;
  load_model(app, "Cubic map");
  check(app.bridge_mode == AppState::BridgeMode::Classic && app.bridge_family == Family::OddCubic,
        "Side-by-side lost the family when switching presets");
  load_model(app, "Newton fractal");
  check(!view_valid(app, AppState::ActiveView::Scene3DBridge), "Empty bridge offered for a parameterless map");
  load_model(app, "Mandelbrot/Julia");
  auto live_params = app.param_values;
  app.fractal_param_cx_index = 1;
  app.fractal_param_cy_index = 0;
  check(open_selected_julia(app, .25, -1) && app.julia_only &&
            app.active_view == AppState::ActiveView::FamilyPlanes && app.slice_re == -1 && app.slice_im == .25 &&
            app.param_values == live_params, "Selected Julia opened at the wrong parameter or changed the model");
  app.slice_im = 0;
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
  double seed_c = -1, seed_x = 0;
  auto branch = trace_periodic(Family::Quadratic, 2, seed_c, seed_x, -2, .25);
  FlipSeed flip{};
  check(branch.points.size() > 20 && branch_flip(branch, flip) && std::abs(flip.c + 1.25) < 1e-6,
        "Quadratic period-two flip missing");
  bool repelling = false;
  for (const auto &q : branch.points) {
    check(primitive_cycle(q, 2) && std::abs(q.multiplier - 4 * (q.c + 1)) < 1e-6,
          "Incorrect period-two branch or multiplier");
    repelling |= q.multiplier < -2;
  }
  check(repelling, "Trace stopped at loss of stability");
  auto four = doubled_branch(Family::Quadratic, branch, -2, .25, seed_c, seed_x);
  check(four.period == 4 && branch_flip(four, flip) && std::abs(flip.c + 1.3681) < .001,
        "Period-four branch or flip missing");
  auto eight = doubled_branch(Family::Quadratic, four, -2, .25, seed_c, seed_x);
  check(eight.period == 8 && eight.points.size() > 8, "Period-eight branch switch failed");
  check(trace_periodic(Family::Power3, 2, 0, 0, -1, 1).points.empty(),
        "A fixed point was accepted as primitive period two");
  load_model(app, "Buddhabrot");
  check(app.active_view == AppState::ActiveView::Fractal &&
            app.fractal_mode == AppState::FractalMode::Buddhabrot,
        "Buddhabrot preset did not open the density view");
  app.buddha_batch = 2048;
  auto saved_params = app.param_values;
  compute_buddhabrot(app, 64, 48, pixels, true);
  auto first = app.buddha_accum;
  check(std::set<uint32_t>(pixels.begin(), pixels.end()).size() > 10 && app.buddha_samples == 2048,
        "Buddhabrot failed to accumulate or draw");
  compute_buddhabrot(app, 64, 48, pixels, false);
  check(first != app.buddha_accum && app.buddha_samples == 4096, "Histogram did not refine");
  compute_buddhabrot(app, 64, 48, pixels, true);
  check(first == app.buddha_accum && app.param_values == saved_params,
        "Restart changed samples or live parameters");
  app.buddha_min_escape = app.fractal_max_iter + 1;
  compute_buddhabrot(app, 64, 48, pixels, true);
  check(std::all_of(app.buddha_accum.begin(), app.buddha_accum.end(), [](auto n) { return n == 0; }),
        "Orbits outside the escape-time filter contributed density");
  std::puts("Fractal renderer and orbit-cut checks passed");
}
