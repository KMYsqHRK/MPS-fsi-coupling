# MPS-fsi-coupling

2D fluid–structure interaction (FSI) with the MPS (Moving Particle Semi-implicit) method.
Two existing particle solvers are coupled in a partitioned way:

| Part | Engine | Submodule |
|---|---|---|
| fluid (incompressible, free surface) | [MPS-Basic](https://github.com/MPS-Basic/MPS-Basic) | `MPS-Basic/` → fork [KMYsqHRK/MPS-Basic](https://github.com/KMYsqHRK/MPS-Basic), branch `fsi-coupling` |
| elastic solid | [MPS_elastic](https://github.com/KMYsqHRK/MPS_elastic) | `MPS_elastic/` → `master` |
| coupling layer, `fsi` executable, benchmarks | this repository | `coupled/` |

日本語の説明: [docs/README_ja.md](docs/README_ja.md)

## Method in short

- Every solid particle has a *mirror* Wall particle in the fluid. The solid moves the mirrors (position, velocity);
  the fluid returns the pressure force on each mirror, which is applied to the solid particle as an external
  acceleration.
- The fluid time step is the macro step; the solid is sub-stepped (`substeps`) to satisfy its elastic-wave CFL.
- **Strong coupling** (default, `iterations > 1`): fixed-point iterations on the interface force with Aitken
  relaxation, restoring both engines to t^n in every iteration. This removes the added-mass instability that
  appears for solid/fluid density ratios close to 1 (≈ 3 iterations per step in the benchmarks).
- **Weak coupling** (`iterations: 1`): one exchange per step (cheaper, unstable for light structures).

See [docs/method.md](docs/method.md) for details and [docs/known_issues.md](docs/known_issues.md) for the
current limitations (in particular: the elastic model is about 2× softer than linear-elasticity theory).

## Build

```bash
git clone --recursive https://github.com/KMYsqHRK/MPS-fsi-coupling.git
cd MPS-fsi-coupling
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

- Requires a C++17 compiler and CMake ≥ 3.14. Eigen 5.0.0, yaml-cpp 0.9.0, argparse v3.0 and
  fast-cpp-csv-parser are fetched automatically (once, shared by both engines).
- OpenMP (≥ 4.5) is used if found; `-DCOUPLED_USE_OPENMP=OFF` disables it.
- Executables: `build/coupled/fsi` (coupled solver) and `build/MPS_elastic/mps` (solid only, for validation).
- Tested on Windows 11 with TDM-GCC 10.3 (`-DCMAKE_CXX_COMPILER=g++ -DCMAKE_C_COMPILER=gcc`), CMake 4.2, Ninja.
- Cloned without `--recursive`? Run `git submodule update --init --recursive`.

## Run

```bash
./build/coupled/fsi --setting coupled/input/elastic_gate/coupled.yml --output result/elastic_gate
```

- `--output` must be a new directory.
- Output: `fluid/vtu/*.vtu` (fluid + mirror particles), `solid/vtu/*.vtu` (solid), `history.csv`
  (interface force, monitored displacements, Courant numbers, coupling iterations/residual per step).
- ParaView: open `fluid/vtu/output_..vtu` and `solid/vtu/output_..vtu` as time series and use the
  *Points* / *Point Gaussian* representation.

## Benchmarks

| Directory | Problem |
|---|---|
| `coupled/input/elastic_gate` | water column (0.10 × 0.145 m) on an elastic gate clamped at the bottom; strong coupling to 1 s (≈ 8 min) |
| `coupled/validation/elastic_cantilever` | solid only: cantilever bending / bar tension vs. beam theory |

## coupled.yml

| Key | Meaning |
|---|---|
| `fluid`, `solid` | settings.yml of each engine (relative to coupled.yml) |
| `substeps` | `dt_solid = dt_fluid / substeps`; the elastic-wave CFL `dt_solid·c/l0` is checked at start-up (> 1: error) |
| `endTime`, `outputPeriod` | end time and output interval of the coupled run (the engines' own values are ignored) |
| `exchange.pressure` | `false`: one-way coupling (solid → fluid only) |
| `exchange.pressureForm` | `symmetric` (default, (p_i+p_j) pair force) / `reaction` (exact reaction of the fluid pressure-gradient term) |
| `iterations` | 1 = weak coupling, > 1 = maximum number of strong-coupling iterations |
| `strong.tolerance` | convergence criterion `|F~ − F| / |F~|` (default 1e-3) |
| `strong.initialRelaxation`, `strong.aitken`, `strong.maxRelaxation` | relaxation of the strong coupling (defaults 0.5, true, 1.0) |
| `forceRelaxation` | weak coupling only: `F^n = ω F_new + (1−ω) F^{n−1}` (does not cure the added-mass instability) |
| `checks.wallCflWarning`, `checks.solidWaveCflWarning` | warning thresholds |

## Tools

- `coupled/tools/fix_binary_vtu.py`: repairs binary VTU files written on Windows by MPS-Basic before the
  binary-mode fix (they cannot be opened by ParaView).

## Development

`main` is protected: changes go through pull requests.

## License

MIT (see [LICENSE](LICENSE)). The submodules are distributed under their own licenses
(MPS-Basic: MIT, © Koshizuka-Shibata Laboratory; MPS_elastic: see its repository).
