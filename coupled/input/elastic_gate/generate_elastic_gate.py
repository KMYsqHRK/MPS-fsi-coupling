"""Generate the particle files of the elastic-gate benchmark.

    python generate_elastic_gate.py            # writes fluid/fluid.prof and solid/solid.prof

2D, depth 1.  All lengths in metres.

          y
          |  open top
          |W|~~~~~~~~ |  |                 |W|
          |W| water   |G |   dry           |W|     W : Wall (2 rows) + DummyWall (2 rows)
          |W|         |G |                 |W|     G : gate (solid engine, mirrored as Wall in the fluid)
          |W|_________|G |_________________|W|
          |WWWWWWWWWWW|FF|WWWWWWWWWWWWWWWWWWW|     F : clamped rows of the gate (solid type Fixed),
          +----------------------------------> x        replacing the floor particles below the gate

The fluid prof must not contain particles at the positions of the solid particles (distance 0 breaks the
weight function), therefore floor particles under the gate are removed (they are provided by the Fixed rows).

prof formats
    fluid (MPS-Basic)  : type x y z vx vy vz                  Ghost=0 Fluid=1 Wall=2 DummyWall=3
    solid (MPS_elastic): type x y z vx vy vz angle angularVel Fixed=0 Elastic=1 Ghost=2
"""

import pathlib

# ----------------------------------------------------------------- parameters
L0 = 0.005  # particle distance (must match both settings.yml)

WATER_W = 0.10  # water column width  -> 20 columns (x = 0 .. 0.095)
WATER_H = 0.145  # water column height -> 29 rows    (y = 0 .. 0.140)

GATE_X0 = 0.10  # x of the gate's wetted (left) column
GATE_COLS = 4  # gate thickness = GATE_COLS * L0 (>= 4 for bending)
GATE_ROWS = 30  # elastic rows above the floor     (y = 0 .. 0.145)
GATE_FIXED_ROWS = 3  # clamped rows below the floor (y = -L0 .. -3 L0)

TANK_W = 0.30  # inner width of the tank (x = 0 .. TANK_W)
TANK_H = 0.30  # height of the side walls
WALL_LAYERS = 2
DUMMY_LAYERS = 2

FLUID, WALL, DUMMY = 1, 2, 3  # fluid prof types
FIXED, ELASTIC = 0, 1  # solid prof types


def n(length: float) -> int:
    return int(round(length / L0))


def main() -> None:
    here = pathlib.Path(__file__).resolve().parent
    eps = 1e-3 * L0

    # ----- solid (gate) -----
    gate_ix0 = n(GATE_X0)
    solid = []
    for ix in range(gate_ix0, gate_ix0 + GATE_COLS):
        for iy in range(-GATE_FIXED_ROWS, GATE_ROWS):
            solid.append((FIXED if iy < 0 else ELASTIC, ix * L0, iy * L0))
    solid_cells = {(round(x / L0), round(y / L0)) for _, x, y in solid}

    # ----- fluid tank + water -----
    nx_in, ny_in = n(TANK_W), n(TANK_H)
    layers = WALL_LAYERS + DUMMY_LAYERS
    fluid = []
    for ix in range(-layers, nx_in + 1 + layers):
        for iy in range(-layers, ny_in + 1):
            if (ix, iy) in solid_cells:
                continue  # occupied by the gate (incl. its clamped rows)
            inside_x = 0 <= ix <= nx_in
            inside_y = iy >= 0
            if inside_x and inside_y:
                # inner region: water on the left of the gate, otherwise empty
                if ix < n(WATER_W) and iy < n(WATER_H):
                    fluid.append((FLUID, ix * L0, iy * L0))
                continue
            # distance (in layers) from the inner region
            dx = -ix if ix < 0 else (ix - nx_in if ix > nx_in else 0)
            dy = -iy if iy < 0 else 0
            depth = max(dx, dy)
            fluid.append((WALL if depth <= WALL_LAYERS else DUMMY, ix * L0, iy * L0))

    # sanity: no fluid particle on a solid site
    for t, x, y in fluid:
        for _, xs, ys in solid:
            assert abs(x - xs) > eps or abs(y - ys) > eps

    def write(path: pathlib.Path, rows, solid_format: bool) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="\n") as f:
            f.write("0\n")
            f.write(f"{len(rows)}\n")
            for t, x, y in rows:
                extra = " 0 0" if solid_format else ""
                f.write(f"{t} {x:.6f} {y:.6f} 0 0 0 0{extra}\n")

    write(here / "fluid" / "fluid.prof", fluid, solid_format=False)
    write(here / "solid" / "solid.prof", solid, solid_format=True)

    count = lambda rows, t: sum(1 for r in rows if r[0] == t)
    print(f"fluid.prof: {len(fluid)} particles (fluid {count(fluid, FLUID)}, wall {count(fluid, WALL)}, "
          f"dummy {count(fluid, DUMMY)})")
    print(f"solid.prof: {len(solid)} particles (elastic {count(solid, ELASTIC)}, fixed {count(solid, FIXED)})")
    print(f"gate: x = {GATE_X0:.3f} .. {(gate_ix0 + GATE_COLS - 1) * L0:.3f}, "
          f"height {GATE_ROWS * L0:.3f} m, thickness {GATE_COLS * L0:.3f} m")


if __name__ == "__main__":
    main()
