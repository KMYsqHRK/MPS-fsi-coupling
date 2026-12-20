"""Solid-only stiffness check of MPS_elastic against linear elasticity.

The elastic-gate column (4 x 30 Elastic particles, clamped by 3 Fixed rows) is loaded by a body force
and the time-averaged tip displacement is compared with beam / bar theory:

  bending : body force g_x  -> uniform load q = rho g t,   delta = q L^4 / (8 E I),   I = t^3 / 12
  tension : body force +g_y -> self-weight bar,            delta = rho g L^2 / (2 E)

The 2D engine uses the 3D Lame constants, i.e. plane strain, so the expected ratio to the plane-stress
values is 1 - nu^2 (0.84 here); both ratios are printed. Theory uses the discretised size: t = cols * l0,
L = rows * l0 (clamp at the mid-plane between the last Fixed and the first Elastic row).
Each run starts from rest, so the tip oscillates around the static value: the mean after the first
sixth of the run is used.

usage:
  python cantilever_check.py --exe build/MPS_elastic/mps.exe --out result/cantilever [--l0 0.005 | --nt 4]
"""

import argparse
import glob
import os
import subprocess
import sys

E, NU, RHO = 4.0e6, 0.4, 1100.0
WIDTH, LENGTH = 0.02, 0.15  # gate thickness t and length L [m]

SETTINGS = """dim: 2
particleDistance: {l0}
dt: {dt}
endTime: {end}
outputPeriod: 0.002
cflCondition: 0.3
numPhysicalCores: 4
domainMin: [-0.04, -0.04, 0.0]
domainMax: [0.34, 0.36, 0.0]
elasticdensity: {rho}
elasticratio: {E}
poissonratio: {nu}
gravity: [{gx}, {gy}, 0.0]
collisionDistanceRatio: 0.4
coefficientOfRestitution: 0.2
radiusRatioForDivergence: 3.1
radiusRatioForGradient: 3.1
radiusRatioForLaplacian: 3.1
profPath: ./solid.prof
"""


def write_case(case_dir, l0, cols, rows, gx, gy, end):
    os.makedirs(case_dir, exist_ok=True)
    rec = []
    for ix in range(cols):
        for iy in range(-3, rows):
            rec.append((0 if iy < 0 else 1, 0.1 + ix * l0, iy * l0))
    with open(os.path.join(case_dir, "solid.prof"), "w", newline="\n") as f:
        f.write("0\n%d\n" % len(rec))
        for t, x, y in rec:
            f.write("%d %.10f %.10f 0 0 0 0 0 0\n" % (t, x, y))
    dt = 1.25e-5 * l0 / 0.005
    with open(os.path.join(case_dir, "settings.yml"), "w", newline="\n") as f:
        f.write(SETTINGS.format(l0=repr(l0), dt=dt, end=end, rho=RHO, E=E, nu=NU, gx=gx, gy=gy))


def load(path):
    lines = open(path).read().split("\n")
    n = int(lines[1])
    return [list(map(float, l.split())) for l in lines[2:2 + n]]


def mean_tip(out_dir, axis):
    files = sorted(glob.glob(os.path.join(out_dir, "prof", "*.prof")))
    p0 = load(files[0])
    ytop = max(r[2] for r in p0 if r[0] == 1)
    tip = [i for i, r in enumerate(p0) if r[0] == 1 and abs(r[2] - ytop) < 1e-9]
    disp = [sum(load(f)[i][axis] - p0[i][axis] for i in tip) / len(tip) for f in files]
    tail = disp[len(disp) // 6:]
    return sum(tail) / len(tail)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True, help="standalone MPS_elastic executable")
    ap.add_argument("--out", required=True)
    ap.add_argument("--l0", type=float, default=0.005)
    ap.add_argument("--nt", type=int, help="particles across the thickness (overrides --l0: l0 = 0.02 / nt)")
    ap.add_argument("--end", type=float, default=0.6)
    a = ap.parse_args()

    if a.nt:
        a.l0 = WIDTH / a.nt
    cols, rows = round(WIDTH / a.l0), round(LENGTH / a.l0)
    t, L = cols * a.l0, rows * a.l0
    I = t ** 3 / 12
    cases = {
        "bending": (10.0, 0.0, 1, RHO * 10.0 * t * L ** 4 / (8 * E * I)),
        "tension": (0.0, 1000.0, 2, RHO * 1000.0 * L ** 2 / (2 * E)),
    }
    for name, (gx, gy, axis, theory) in cases.items():
        case = os.path.join(a.out, name)
        write_case(os.path.join(case, "input"), a.l0, cols, rows, gx, gy, a.end)
        os.makedirs(os.path.join(case, "output"), exist_ok=True)
        with open(os.path.join(case, "run.log"), "w") as log:
            subprocess.run([os.path.abspath(a.exe), "-s", os.path.join(case, "input", "settings.yml"), "-o",
                            os.path.join(case, "output")], stdout=log, stderr=subprocess.STDOUT, check=True)
        m = mean_tip(os.path.join(case, "output"), axis)
        print("%-8s l0=%.4g (%d across)  tip mean=%.4e m  theory(plane stress)=%.4e m  "
              "ratio=%.2f  (plane strain: %.2f)" % (name, a.l0, cols, m, theory, m / theory,
                                                    m / (theory * (1 - NU ** 2))))
    sys.stdout.flush()


if __name__ == "__main__":
    main()
