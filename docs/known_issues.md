# Known issues and limitations

## 1. The elastic model is about 2× softer than linear elasticity

`coupled/validation/elastic_cantilever/cantilever_check.py` loads a clamped 4 × 30 particle column
(E = 4 MPa, ν = 0.4, ρ = 1100) by a body force and compares the time-averaged tip displacement with theory
(plane stress):

| Case | l0 | displacement / theory |
|---|---|---|
| bending, uniform load (δ = qL⁴/8EI) | 5 mm | 2.18 |
| bending | 2.5 mm | 2.00 |
| tension, self-weight bar (δ = ρgL²/2E) | 5 mm | 1.95 |

The ratio does not change with the resolution, so it is a constant factor of the formulation, not a discretisation
error. One candidate: `gradient_calculator.cpp` uses the average (div_i + div_j)/2, which inside a regular lattice is
half of the difference form (div_j − div_i); replacing it with the difference form, however, is unstable. The engine
is left unchanged until the formulation is checked. Until then deflections of coupled runs are ≈ 2× too large and
quantitative comparisons with experiments should take this into account.

```bash
python coupled/validation/elastic_cantilever/cantilever_check.py --exe build/MPS_elastic/mps --out result/cantilever
```

## 2. Other limitations

- 2D only (`dim: 2` is checked). Fluid and solid must use the same particle distance l0.
- The solid neighbour lists are built once (MPS_elastic): no self contact, no topology change.
- No contact between the solid and fluid walls (tank): the solid engine does not know the walls, so a strongly
  deformed structure can pass through them.
- Fixed solid particles are rotated by the solid engine like the others (not a perfect clamp).
- Viscous forces are not exchanged; the solid particle rotation is not transferred to the fluid.
- Single-phase fluid: no air. Entrapped air cavities (e.g. after a jet hits a wall) are not modelled.
- The fluid starts from rest without a hydrostatic pre-run: with the implicit solver the pressure builds up during
  the first steps and the structure is loaded impulsively (overshoot of the first deflection).
