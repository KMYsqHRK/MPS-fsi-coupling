# Coupling method

## Interface: mirror particles

- At start-up every solid particle `k` is appended to the fluid particle set as a Wall particle with id
  `offset + k` (*mirror*). The solid particles must not overlap fluid particles (distance ≥ 0.5 l0 is checked).
- **Solid → fluid** (`pushKinematics`): position and translational velocity of every solid particle are copied to its
  mirror. The fluid treats the mirrors as ordinary (moving) walls: they enter the number density, the pressure
  Poisson equation and the viscous term.
- **Fluid → solid** (`readForce`, `applyForce`): after the fluid pressure gradient has been computed, the fluid engine
  evaluates the force on each Wall particle (`MPS::calWallReactionForce`, enabled by `computeWallReactionForce`):

  F_j = l0^d · (d / n0) · Σ_i p_ij (r_j − r_i) w(|r_ij|),  p_ij = (p_i + p_j) / |r_ij|²

  The symmetric pair term makes the force exchange antisymmetric; for a uniform pressure p on a flat wall it gives
  exactly p per unit wall length. The force is applied to the solid as `externalAcceleration = F / (ρ_s l0^d)`,
  constant during the solid sub-steps. (`exchange.pressureForm: reaction` uses the exact reaction of the fluid
  gradient term instead; with the implicit solver it only transmits p_j − p'_i and underestimates the force.)
- Viscous forces are not exchanged; the particle rotation of the solid is not transferred to the fluid.

## Time stepping

`dt_fluid` (from the fluid settings) is the macro step; the solid takes `substeps` steps of
`dt_solid = dt_fluid / substeps`. The elastic-wave CFL `dt_solid · c / l0` with `c = sqrt((λ + 2μ) / ρ_s)` is checked
at start-up, the displacement of the solid per fluid step (`wall_cfl = max|v_s| dt_fluid / l0`) at every step.

### Weak coupling (`iterations: 1`)

```
push solid(t^n) -> mirrors;  fluid t^n -> t^{n+1};  F = fluid force;  solid t^n -> t^{n+1} with F
```

For solids that are not much heavier than the fluid (ρ_s/ρ_f ≈ 1 for rubber in water) this explicit exchange is
unstable (added-mass effect): the oscillation of the structure grows after a few hundred steps. Under-relaxing the
force in time (`forceRelaxation`) or reducing dt only delays it.

### Strong coupling (`iterations > 1`, default)

```
snapshot fluid(t^n), solid(t^n);   F_0 = converged fluid force of the previous step
for k = 0, 1, ...:
    restore solid(t^n);  solid t^n -> t^{n+1} with F_k
    restore fluid(t^n);  push solid(t^{n+1}) -> mirrors;  fluid t^n -> t^{n+1};  F~ = fluid force
    r_k = F~ − F_k  (Elastic particles);   stop if |r_k| / |F~| < tolerance
    F_{k+1} = F_k + ω_k r_k,   ω_k = −ω_{k−1} r_{k−1}·(r_k − r_{k−1}) / |r_k − r_{k−1}|²   (Aitken)
```

The state of both engines is fully contained in their particle arrays (the pressure solver and the neighbour
buckets are rebuilt every step), so a snapshot is a copy of `particles`. If the iteration limit is reached, the last
consistent fluid/solid pair is accepted with a warning.

Elastic gate benchmark (ρ_s = 1100, 1 s): weak coupling becomes unstable after ≈ 0.4 s (force standard deviation
94.6 N/m, wall CFL 0.41 in 0.6–1.0 s); strong coupling stays stable (5.2 N/m, 0.010) with 3.0 iterations per step on
average and costs ≈ 3.4× the weak coupling.

## Changes in the engines

| Engine | Change |
|---|---|
| MPS-Basic (fork, branch `fsi-coupling`) | `Particle::reactionForce`, `MPS::calWallReactionForce()` (off by default); bug fixes: `std::abs` in the free-surface detection (no free surface was detected in Release builds with some compilers), binary VTU written in binary mode (unreadable on Windows) |
| MPS_elastic | namespace `mps::elastic`; `Particle::externalAcceleration`; shear modulus μ = E / (2(1+ν)) (was E(1+ν)/2); CMake library target |
