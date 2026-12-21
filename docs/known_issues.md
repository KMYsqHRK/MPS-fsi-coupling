# Known issues and limitations

## 1. Bending stiffness depends on the resolution across the thickness

Up to MPS_elastic `27ef964` the elastic force was exactly half of Navier's equation, so structures were ≈ 2×
too soft (cantilever 2.0–2.2×, bar 1.95×). Two operators each lost a factor of 2: the averaged gradient
(div_i + div_j)/2 and the shear-term normalisation d/n0 instead of 2d/n0. This is fixed in
[MPS_elastic PR #3](https://github.com/KMYsqHRK/MPS_elastic/pull/3), the version this repository pins.

`coupled/validation/elastic_cantilever/cantilever_check.py` loads a clamped column (t = 0.02 m, L = 0.15 m,
E = 4 MPa, ν = 0.4, ρ = 1100) by a body force and compares the time-averaged tip displacement with theory. The
2D engine uses the 3D Lamé constants, i.e. it is **plane strain** (E / (1 − ν²)):

| particles across t | bending (δ = qL⁴/8EI) / theory | tension (δ = ρgL²/2E) / theory |
|---|---|---|
| 3 | 1.57 | 1.19 |
| 4 | 1.40 | 1.15 |
| 6 | 1.20 | 1.09 |
| 8 | 1.11 | 1.07 |

The remaining error decreases with the resolution across the thickness. It is a discretisation error,
mostly from the missing neighbours at the free surfaces, where bending stresses peak. Thin plates resolved by
only a few particles are therefore still too soft in bending, e.g. 1.6× with 3 particles.

```bash
python coupled/validation/elastic_cantilever/cantilever_check.py --exe build/MPS_elastic/mps --out result/cantilever --nt 4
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
