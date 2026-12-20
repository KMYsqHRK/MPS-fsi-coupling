# Dam-break flow impacting an elastic plate

Benchmark of Liao et al. (2015), simulated with SPH by Sun et al. (2019):

- K. Liao, C. Hu, M. Sueyoshi, *Free surface flow impacting on an elastic structure: Experiment versus numerical
  simulation*, Applied Ocean Research 50 (2015) 192–208.
- P.N. Sun, D. Le Touzé, A.-M. Zhang, *Study of a complex fluid-structure dam-breaking benchmark problem using a
  multi-phase SPH method with APR*, Engineering Analysis with Boundary Elements 104 (2019) 240–258.

```
      |W|~~~~~~~~~~|G|                                       |W|    tank 0.8 m wide, open top
      |W|  water   |G|                                       |W|    water column 0.2 m x H (H = 0.2, 0.3, 0.4 m)
      |W|  0.2 x H |G|                    |P|                |W|    gate G lifted by h_g(t)
      |W|__________|G|____________________|P|________________|W|    rubber plate P: 0.004 x 0.09 m, clamped,
      |WWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW|F|WWWWWWWWWWWWWWWWWW|    left face at x = 0.6 m (0.2 m from the right wall)
      0            0.2                    0.6                 0.8
```

| | value | source |
|---|---|---|
| water | ρ = 997 kg/m³, ν = 1e-6 m²/s | Sun et al. |
| rubber plate | ρ_s = 1161.54 kg/m³, E = 3.5 MPa, ν = 0.45 | Sun et al. |
| plate | height 0.09 m, **thickness 0.004 m** | height: Sun et al. Fig. 1; thickness: Liao et al. (not given in Sun et al.) |
| gate lift | h_g(t) = −285.115 t³ + 72.305 t² + 0.1463 t (fit, valid for t ≲ 0.13 s) | Sun et al. Eq. (22) |
| markers | plate centre line at h = 0.0875, 0.065, 0.04 m | Sun et al. |

## Generate and run

```bash
# case directory coupled/input/dambreak_plate/H0.40_l0-1.0mm/ (not tracked by git)
python coupled/input/dambreak_plate/generate_dambreak_plate.py --H 0.4 --l0 0.001
./build/coupled/fsi --setting coupled/input/dambreak_plate/H0.40_l0-1.0mm/coupled.yml --output result/dambreak_H0.4
```

Options: `--H` (0.2 / 0.3 / 0.4), `--l0` (must divide 4 mm: 0.001 is the smallest practical value with 4 particles
across the plate; 0.002 gives only 2 and is meant for quick checks), `--end` (default 1.0 s), `--out` (output
period, default 0.01 s), `--tank-height` (default 0.8 m), `--case`.

The generator also writes the settings: dt_fluid = 0.04·l0 s (Courant 0.16 at 4 m/s), the number of solid
sub-steps from the elastic-wave CFL (≈ 0.4), strong coupling, the gate as a moving wall and the three markers as
monitors.

Output: `history.csv` contains `marker1_dx, marker1_dy, ...` (mean displacement of the solid particles nearest to
each marker; 2–4 particles when the marker lies between particle rows/columns) besides the plate force and the
coupling statistics. Compare `marker*_dx` with Fig. 4, 9 and 12 of Sun et al. / the experiment of Liao et al.

## Modelling

- **Gate**: rigid Wall particles (3 layers, 0.02 m higher than the water) moved by `h_g(t)` through `movingWalls`
  in `coupled.yml`; they are removed (Ghost) when the gate bottom is 0.02 m above the initial water level
  (t = 0.062 / 0.079 / 0.095 s for H = 0.2 / 0.3 / 0.4 m), i.e. before the end of the fitted range.
- **Plate**: Elastic particles, clamped by 3 Fixed rows embedded in the floor (the floor particles at these sites are
  removed; the Fixed rows act as floor for the fluid).
- **Single phase**: air is not modelled. Sun et al. show that single- and multi-phase results agree until the
  flow hits the right wall and an air cavity is entrapped (t ≈ 0.35 s for H = 0.2 m); later the single-phase
  model deviates (no cushioning by the cavity).

## Cost (Windows, 1 machine, OpenMP)

Measured for H = 0.2 m, l0 = 2 mm (15 k fluid particles, dt = 8e-5 s): ≈ 0.3 s per step before the impact
(the interface force is zero, so the strong coupling needs one iteration), ≈ 1.5–2.5 s per step after the impact
(4–5 coupling iterations, each a full fluid step). The finer cases scale roughly with the number of fluid particles
(H = 0.4 m, l0 = 1 mm: 90 k particles, dt = 4e-5 s, 25 000 steps per simulated second), i.e. days of wall time;
use `--end` and coarse runs to check a setup first.

## Caveats

- The elastic model of MPS_elastic is currently ≈ 2× softer than linear-elasticity theory
  ([docs/known_issues.md](../../../docs/known_issues.md)); the plate deflections are expected to be too large until
  this is resolved.
- 2D, plane formulation; viscous forces are not transferred to the plate.
