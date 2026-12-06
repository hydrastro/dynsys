# dynsys

An interactive visualizer and analyzer for dynamical systems — phase portraits,
attractors, basins of attraction, and continuation/bifurcation analysis aimed at
MatCont-style parity — built in C++17 on Dear ImGui + GLFW/OpenGL, with an
optional exact-symbolic (CAS) path.

You describe a system of ODEs or a map in a small `.dyn` text format; dynsys
renders the flow, finds and classifies equilibria, traces limit cycles,
continues bifurcations in one and two parameters, locates and continues codim-2
points, solves homoclinic/heteroclinic connections, and — when the CAS bridge is
available — computes exact eigenvalues and certified derivatives.

![dynsys screenshot](docs/screenshot.png)

## Features

**Phase-space visualization**
- 2-D phase portraits with orbits, nullclines, flow-direction arrows, and a
  speed-colored vector field.
- 3-D attractor view with interactive rotate/pan/zoom.
- Poincaré sections with configurable crossing direction.
- Discrete maps and iterated function systems (IFS) in addition to ODE flows.

**Equilibria & local analysis**
- Automatic equilibrium finding with linear classification (node/saddle/focus/
  center, stability) and stable/unstable manifolds.
- Eigenvalues, Jacobians (finite-difference), determinants.

**Continuation & bifurcations (codim-1)**
- Equilibrium continuation with fold, Hopf, and branch-point detection, plus
  branch switching.
- First Lyapunov coefficient (Hopf criticality); fold and cusp normal forms.

**Codim-2**
- Two-parameter fold and Hopf curves with codim-2 detection: Bogdanov-Takens,
  cusp, generalized-Hopf (Bautin), zero-Hopf (fold-Hopf), and Hopf-Hopf —
  each with its normal-form coefficients.
- Direct codim-2 point location (Bogdanov-Takens), and continuation of the BT,
  zero-Hopf, cusp, and Hopf-Hopf loci as curves in a third parameter.

**Limit cycles**
- Limit-cycle continuation by orthogonal collocation + pseudo-arclength with an
  adaptive mesh, and Floquet multipliers.
- Cycle bifurcation curves: fold-of-cycles (LPC), period-doubling (PD), and
  Neimark-Sacker (NS); branch-point-of-cycles.

**Global connections**
- Homoclinic and heteroclinic orbit solving and continuation, including a
  seed-by-integration helper, a defining-system locator, and a Lin's-method
  path for homoclinic detection.

**Invariants & chaos**
- Lyapunov spectrum and Kaplan-Yorke (Lyapunov) dimension.
- Basins of attraction (single-threaded and parallel/deterministic) and
  fractal/escape-time renders.
- Box-counting (fractal) dimension.

**Exact-symbolic path (optional CAS bridge)**
- When the `lizard` interpreter and the Sangaku CAS are available, eigenvalues,
  equilibria, and derivatives can be computed symbolically; the bridge degrades
  gracefully to the numeric path when they are absent. See the note under
  *Dependencies* — this path is under active development.

**Headless mode**
- A `--headless` runner for batch integration, differential testing, and
  benchmarking without opening a window.

## Exploring a bifurcation in 3D

Load **Cubic map** and choose **family** on the main toolbar. The parameter
plane and initial-state plane show the same equation, `z → cz − z³`.
Click the left plane to select `c`. The horizontal gold line selects a
constant Im(c); the diagram below samples late critical-orbit values along
that entire line. Click the diagram to inspect a different real part of c.
Choose **Real axis** to follow the real cubic family. Its positive fixed
point for c > 1 is √(c−1), with multiplier 3−2c; at c = 2 it reaches −1.

Zoom with the wheel, **+**/**=**, or **−** (including keypad keys) over the
plot you want to inspect. Right-drag either plane to pan. **3D slices**
opens the native bridge at the selected parameter, with the same horizontal
cut. In the 3D controls, hide **filled slices** and choose **Front projection**
to isolate the late orbit. Finite iteration budgets approximate the pictures.

The power families of degree 2, 3 and 4, the odd cubic, and the sine preset use
their own equations. Logistic uses the conjugate quadratic coordinates
`c = r(2-r)/4`, `z = r(1/2-x)`. The sine image uses a finite orbit cutoff.
For **Hénon map 2D**, open **3D bridge → current system** and select **Stack
phase portraits**. Sweep `a` with `b` fixed: each slice contains sampled
`(x,y)` iterates. **Inspect one attractor** isolates one parameter value.

In **Bifurcation**, enable **Fixed-point branch** for a map and a state
coordinate. Green is attracting; dashed red has a multiplier of modulus at
least one. The branch follows one numerical root as the parameter varies.
Use **Find fixed point** first to choose a seed. For scalar maps, click a gold
flip marker to trace a period-two orbit, then click a pink point to open its
cobweb. Iteration and residual tolerances limit what can be resolved close
to a bifurcation.

To read a cascade through a dense cloud, enable **Superimpose bifurcation
cut** in the 3D bridge controls. **Show cut alone** isolates those samples.
Both passes use the original 3D coordinates. The projection solid highlights
its real parameter row, the Julia stack highlights the selected row, and
the two-parameter sweep highlights its middle sampled slice.

In **family**, choose **Real axis**, then **Real fixed-point branches** to
show attracting branches in green and neutral or repelling branches in
dashed orange. **Compare real basins** samples evenly spaced real initial
states and shows the fraction reaching each detected attracting cycle.
Hover a column for the counts. Try the cubic map at `c = 1.5` with seed
interval ±1 to see the two symmetric attracting fixed points. Cycle IDs
are nearest matches between adjacent parameter samples. The test checks
periods up to eight, leaves inconclusive starts gray, and counts orbits
crossing the cutoff separately. The fractions depend on the seed interval,
number of starts, and transient length.

**Orbit sampling** controls the number of parameter samples, transient
steps and retained iterates for the family diagram and Julia stack. **Export
visible orbit cut** writes the complex parameter, complex orbit value, and
iteration of each retained point to CSV with the sampling settings.

In **fractal**, Logistic, Cubic and Sine open their complex family portrait.
Shift-click a parameter there to open its initial-state plane. Disable
**Complex family plane** for the real parameter versus initial-state
portrait. The vertical axis increases upwards by default and can be
reversed. The Newton preset declares `fractal_test = convergence` to allow a
large finite excursion before the orbit reaches a root. The same option is
available to custom map models. Run `make test-fractal-renderer` in the
native build environment to exercise the production pixel sampler.

### Following a cycle after period doubling

Load **Complex quadratic (Mandelbrot/Julia)** and open **family** or **3D
bridge**. Under **Periodic branches**, choose period 2, seed parameter −1 and
seed state 0, then **Trace periodic branch**. The orbit alternates between
0 and −1 at this seed. Green segments attract, orange dashes mark
non-attracting segments, and white rings mark estimated flips. The first
flip occurs at parameter −1.25. Choose **Trace doubled period** there to
follow period 4. Repeat on the period-4 branch to follow period 8.

The tracer solves the real cycle equation using pseudo-arclength continuation
in both directions within the family plot’s parameter range. It accepts
primitive periods 2 through 8 for the registered real map families, rejects
lower-period roots, and draws each phase point of the orbit. A branch can end
at the plot boundary, a phase collision, or a numerical correction failure.
A missing trace is inconclusive. Flip parameters are interpolated between
samples. A trace on the real axis is visible on the real Julia row and the
3D projection solid.

### Buddhabrot

Select **Fractals / Buddhabrot** in the preset picker. This opens an
accumulating image of the states visited by escaping quadratic critical
orbits. **Samples per frame** sets the work budget. **Minimum escape
iteration** lets you emphasize longer-lived trajectories. **Pause
accumulation** holds the picture for inspection, and **Restart accumulation**
replays the deterministic sample stream. Changing the displayed bounds
starts a histogram in the new coordinates.

### Julia and bridge views

In **family**, select a parameter in the left plane, then choose **Julia only**
in the toolbar to use the main plot for its dynamical plane. **Linked planes**
returns to the same selection and zoom. The controls stay against the left
edge as you resize the application.

**3D bridge → side-by-side** places the loaded family's parameter plane and
its late real critical orbit on two faces sharing Re(c). For Logistic, the
heights use the logistic state coordinate. Sine uses its own complex sine
iteration and finite cutoff. **Current system** sweeps the compiled map or
flow over its declared parameter range. Its optional floor for maps uses
initial states for depth, or the second parameter when one is selected.

In **fractal**, uncheck **Complex family plane** on Sine to explore the real
map. All real starts stay bounded for the preset's parameter range. **Shade
bounded orbits by late mean of first state** colors the mean of the last 16
available iterates, which reveals differences within that bounded region.
Turn it off to inspect escape alone.

## Build

The Nix flake provides Dear ImGui, GLEW, GLFW, cglm, OpenGL/X libraries,
TPCAS and DSA. Lizard + Sangaku are optional, available through the `cas` shell.
The repository contains no bundled dependency sources.

```sh
nix flake update tpcas # required once your TPCAS migration is pushed
nix develop        # exports IMGUI_DIR, TPCAS_DIR and DSA_ROOT
make               # builds build/dynsys
make test          # parser/IR and numeric smoke suites; no display required
make run
```

Without Nix, install GLFW/GLEW/cglm/OpenGL development packages and `patch`,
then prepare the pinned dependencies separately:

```sh
git clone https://github.com/hydrastro/ds.git ../dsa
git -C ../dsa checkout 909b4a462410b190db2488cb0fac7fca088af81c
make -C ../dsa
git clone https://github.com/hydrastro/tpcas.git ../tpcas
# TPCAS must include the latest DSA migration patch.
git clone --depth 1 --branch v1.92.8 https://github.com/ocornut/imgui.git ../imgui
make MODE=release TPCAS_DIR=../tpcas DSA_ROOT=../dsa IMGUI_DIR=../imgui
make MODE=release test TPCAS_DIR=../tpcas DSA_ROOT=../dsa
```

TPCAS must contain the DSA migration patch supplied earlier. The build copies
its sources into `build/tpcas/` and applies
[`patches/tpcas-numbers.patch`](patches/tpcas-numbers.patch), which adds decimal
and scientific numeric literals required by `.dyn` expressions. Your supplied
checkout is never modified. Unary minus comes from the migrated TPCAS parser.

The committed TPCAS lock still identifies the last published source revision.
After pushing your TPCAS migration, run `nix flake update tpcas` and commit the
refreshed lock. Until then, use your patched checkout via `TPCAS_DIR`, or run
`nix develop --override-input tpcas path:/absolute/path/to/tpcas`.

`DSA_ROOT` accepts a built checkout or installation prefix. Leave it unset to
use `pkg-config dsa`, or set `DSA_CFLAGS` and `DSA_LIBS` explicitly. `DS_ROOT`
is a legacy alias for `DSA_ROOT`. DSA is linked as `libdsa`; its source files
are no longer compiled into dynsys. Start with a clean build when changing
compiler flags or use `BUILD_ROOT=build-asan` / `build-installed` to keep builds
separate. Tests honour `MODE=asan` as well as the normal build modes.

The DSA repository is still named `hydrastro/ds`. After the rename, change the
clone URL and the `dsa-src` input to `github:hydrastro/dsa/<revision>`, then run
`nix flake update dsa-src`. The optional CAS has its own independent dependency
pins and is not migrated by this update.

### Windows cross-build

```sh
nix develop .#windows    # MinGW-w64 cross toolchain + static GLFW/GLEW
make windows             # -> build/windows/dynsys.exe
```

The cross shell builds a separate target DSA archive and runs its Unicode
generator with the native compiler. The two POSIX-only DSA I/O adapters are
excluded from that archive; dynsys does not use them. For a manual cross build,
supply DSA headers and a MinGW-built archive with `DSA_CFLAGS` / `DSA_LIBS`.

## Dependencies

dynsys is built on a small stack of the author's own libraries, sourced through
the flake:

- **[tpcas](https://github.com/hydrastro/tpcas)** — the typed parser used to read
  `.dyn` expressions. It links against **[DSA](https://github.com/hydrastro/ds)**,
  supplied as a separately built static library by the flake.
- **[lizard](https://github.com/hydrastro/lizard)** + **[sangaku](https://github.com/hydrastro/sangaku)**
  — the exact-symbolic (CAS) backend. The `cas_bridge` shells out to the
  `lizard` binary with Sangaku on the module path.

> **Note on lizard / sangaku.** Lizard is under heavy, active development and
> Sangaku depends on it, so the exact-symbolic path may change in radical ways.
> The CAS bridge is intentionally decoupled (dynsys talks to the `lizard` binary
> through a thin bridge and degrades to the numeric path if it is missing or its
> interface shifts), so the core numeric features keep working regardless. Expect
> the CAS surface to evolve.

## Run

```sh
./build/dynsys                                               # interactive GUI
./build/dynsys --headless examples/lorenz.dyn --steps 10000 # headless integration
```

In the GUI the plot fills the window; controls are in the top toolbar and the
left panel. In 2-D phase view: left-click adds an orbit, left-drag pans, the
wheel (or `+`/`-`) zooms, double-click auto-fits. In 3-D view: left-drag
rotates, right-drag pans, the wheel zooms.

## The `.dyn` format

A system is a short text file. Example (`examples/lorenz.dyn`):

```
state x, y, z
mode = ode
integrator = rk4

param sigma = 10 [0,50]
param rho   = 28 [0,100]
param beta  = 8 / 3 [0,10]

plot3d = x, y, z
observe r = sqrt(x*x + y*y + z*z)

section = z - 27
section_direction = positive
section_plot = x, y

initial x = 0.1
initial y = 0
initial z = 0

dx = sigma * (y - x)
dy = x * (rho - z) - y
dz = x * y - beta * z
```

`mode = ode` integrates a continuous vector field (`dx = ...` per state);
`mode = map` iterates a discrete map; `mode = ifs` runs an iterated function
system. Parameters take an optional `[lo,hi]` range used for the sliders and for
continuation. See `examples/` for maps (Hénon, Thomas), oscillators (Van der
Pol), predator-prey (Lotka-Volterra), and higher-dimensional systems.

## Tests

```sh
make test          # parser/IR and full numeric smoke-test suite
make test-cas      # optional CAS test; skips without LIZARD + SANGAKU_ROOT
nix develop .#cas  # shell with the optional CAS dependencies
```

Each analysis feature is validated against analytic ground truth in the suite.

## Scope

dynsys is an independent tool, not a drop-in replacement for MatCont or AUTO. It
validates its analysis features against known-analytic systems, but it does not
claim their decades-long robustness track record. `docs/MATCONT_COMPARISON.md`
states honestly what is at rough parity and what remains.

## Documentation

See `docs/` for the MatCont comparison (`MATCONT_COMPARISON.md`), the CAS bridge
design (`PHASE_E_CAS_BRIDGE.md`), a worked example (`EXAMPLE_FOOD_CHAIN.md`),
the roadmap, and design notes.
