"""Add displacement and an estimated stress to the solid VTU output of a coupled run (post-processing).

The solid engine writes positions, velocities and angles only. This script reconstructs, for every solid
particle, the deformation gradient from its neighbours' initial and current positions (weighted least
squares, as in MPS_elastic's Hamiltonian module):

    A = sum_j w(|X_ij|) X_ij X_ij^T,   B = sum_j w(|X_ij|) x_ij X_ij^T,   F = B A^-1,

with X_ij the initial and x_ij the current relative position and w = re/r - 1 (r < re). From F it computes
the Green-Lagrange strain E = (F^T F - I)/2, the St. Venant-Kirchhoff stress S = lambda tr(E) I + 2 mu E,
and the Cauchy stress sigma = F S F^T / J. The model is plane strain (E_zz = 0, sigma_zz = lambda tr(E) / J),
like the engine, which uses the 3D Lame constants.

This is an estimate for visualisation: the engine itself does not use this stress. Its Laplacian/divergence
formulation is equivalent to linear elasticity in the interior.

Output: <run>/solid/vtu_stress/output_XXXX.vtu, the input files plus the point arrays
  "Displacement" (vector, m), "Displacement Magnitude" (m), "von Mises Stress" (Pa),
  "Mean Stress" (Pa, (sxx + syy + szz) / 3, positive in tension).

usage:
  python coupled/tools/solid_stress.py result/<run>
"""

import argparse
import glob
import os
import re
import sys

import numpy as np


def read_settings(path):
    s = {}
    for line in open(path, encoding="utf-8"):
        line = line.split("#", 1)[0].strip()
        if ":" in line:
            k, v = line.split(":", 1)
            s[k.strip()] = v.strip()
    return s


def read_prof(path):
    lines = open(path).read().split("\n")
    n = int(lines[1])
    rows = [l.split() for l in lines[2:2 + n]]
    types = np.array([int(r[0]) for r in rows])
    pos = np.array([[float(r[1]), float(r[2])] for r in rows])
    return types, pos


def read_positions(text):
    m = re.search(r"<Points>\s*<DataArray[^>]*>(.*?)</DataArray>", text, re.S)
    v = np.array(m.group(1).split(), dtype=float).reshape(-1, 3)
    return v[:, :2]


def data_array(name, values, ncomp):
    body = "\n".join(" ".join("%.8g" % x for x in np.atleast_1d(row)) for row in values)
    return ("<DataArray NumberOfComponents='%d' type='Float64' Name='%s' format='ascii'>\n%s\n</DataArray>\n"
            % (ncomp, name, body))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("run", help="output directory of fsi (contains solid/)")
    a = ap.parse_args()

    solid = os.path.join(a.run, "solid")
    st = read_settings(os.path.join(solid, "settings.yml"))
    l0 = float(st["particleDistance"])
    re_ = float(st.get("radiusRatioForGradient", "3.1")) * l0
    E, nu = float(st["elasticratio"]), float(st["poissonratio"])
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))

    types, X = read_prof(os.path.join(solid, "solid.prof"))
    n = len(X)
    # neighbours in the initial configuration (the engine's lists are built once, too)
    d = X[None, :, :] - X[:, None, :]  # X_ij = X_j - X_i
    r = np.linalg.norm(d, axis=2)
    w = np.where((r > 0) & (r < re_), re_ / np.where(r > 0, r, 1) - 1, 0.0)
    A = np.einsum("ij,ija,ijb->iab", w, d, d)
    Ainv = np.linalg.inv(A)

    files = sorted(glob.glob(os.path.join(solid, "vtu", "output_*.vtu")))
    if not files:
        sys.exit("no VTU files in %s" % os.path.join(solid, "vtu"))
    out_dir = os.path.join(solid, "vtu_stress")
    os.makedirs(out_dir, exist_ok=True)
    vmax = 0.0
    for f in files:
        text = open(f).read()
        x = read_positions(text)
        if len(x) != n:
            sys.exit("%s: %d points, solid.prof has %d" % (f, len(x), n))
        dx = x[None, :, :] - x[:, None, :]
        B = np.einsum("ij,ija,ijb->iab", w, dx, d)
        F = B @ Ainv
        J = np.linalg.det(F)
        Eg = 0.5 * (np.transpose(F, (0, 2, 1)) @ F - np.eye(2))
        tr = Eg[:, 0, 0] + Eg[:, 1, 1]
        S = lam * tr[:, None, None] * np.eye(2) + 2 * mu * Eg
        sig = F @ S @ np.transpose(F, (0, 2, 1)) / J[:, None, None]
        sxx, syy, sxy = sig[:, 0, 0], sig[:, 1, 1], sig[:, 0, 1]
        szz = lam * tr / J
        vm = np.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2) + 3 * sxy ** 2)
        mean = (sxx + syy + szz) / 3
        u = np.hstack([x - X, np.zeros((n, 1))])
        vmax = max(vmax, vm[types != 0].max())

        arrays = (data_array("Displacement", u, 3)
                  + data_array("Displacement Magnitude", np.linalg.norm(u, axis=1), 1)
                  + data_array("von Mises Stress", vm, 1)
                  + data_array("Mean Stress", mean, 1))
        text = text.replace("</PointData>", arrays + "</PointData>", 1)
        with open(os.path.join(out_dir, os.path.basename(f)), "w", newline="\n") as fo:
            fo.write(text)
    print("%d files -> %s (max von Mises of Elastic particles: %.4g Pa)" % (len(files), out_dir, vmax))


if __name__ == "__main__":
    main()
