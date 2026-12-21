"""Render the frames of a coupled run with ParaView (run with pvpython).

Fluid particles are coloured by pressure. The solid is coloured by the von Mises stress from
solid_stress.py; without it the solid is drawn in one colour. Walls are grey; Ghost particles (e.g. a
removed gate) are hidden.

usage:
  python coupled/tools/solid_stress.py result/<run>          # optional, adds the stress
  pvpython coupled/tools/render_frames.py result/<run> --out result/<run>/frames \
      [--xlim -0.01 0.81] [--ylim -0.01 0.36] [--pmax 3000] [--smax 1e5] [--width 1920] [--radius 0.8]
then
  python coupled/tools/frames_to_video.py result/<run>/frames --fps 10
"""

import argparse
import glob
import os
import re

from paraview.simple import (ColorBy, CreateView, GetColorTransferFunction, GetScalarBar, Hide, Render,
                             SaveScreenshot, Show, Text, Threshold, Transform, XMLUnstructuredGridReader)

FLUID, WALL, DUMMY = 1, 2, 3


def read_time(path):
    with open(path, "rb") as f:
        head = f.read(2048).decode("latin-1")
    m = re.search(r"Name=['\"]Time['\"][^>]*>\s*([-+0-9.eE]+)", head)
    return float(m.group(1)) if m else None


def threshold(src, lo, hi):
    t = Threshold(Input=src)
    t.Scalars = ["POINTS", "Particle Type"]
    t.ThresholdRange = [lo, hi]
    return t


def points(view, src, radius, color=None):
    d = Show(src, view)
    d.SetRepresentationType("Point Gaussian")
    d.GaussianRadius = radius
    try:
        d.ShaderPreset = "Plain circle"
    except Exception:  # older ParaView
        d.ShaderPreset = "Sphere"
    if color is not None:
        d.ColorArrayName = ["POINTS", ""]
        d.AmbientColor = d.DiffuseColor = color
    return d


def bar(lut, view, title, pos, ticks):
    b = GetScalarBar(lut, view)
    b.Title = title
    b.ComponentTitle = ""
    b.Orientation = "Horizontal"
    b.WindowLocation = "AnyLocation"
    b.Position = pos
    b.ScalarBarLength = 0.28
    b.TitleColor = b.LabelColor = [0.1, 0.1, 0.1]
    b.TitleFontSize = b.LabelFontSize = 14
    b.AddRangeLabels = 0
    b.UseCustomLabels = 1
    b.CustomLabels = ticks
    b.LabelFormat = "%.0f"
    b.Visibility = 1
    return b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--out", required=True)
    ap.add_argument("--xlim", type=float, nargs=2, default=[-0.01, 0.81])
    ap.add_argument("--ylim", type=float, nargs=2, default=[-0.01, 0.36])
    ap.add_argument("--pmax", type=float, default=3000.0, help="upper end of the pressure colour map [Pa]")
    ap.add_argument("--smax", type=float, default=1.0e5, help="upper end of the von Mises colour map [Pa]")
    ap.add_argument("--width", type=int, default=1920)
    ap.add_argument("--radius", type=float, default=0.8, help="drawn particle radius in units of l0")
    ap.add_argument("--l0", type=float, help="particle distance (default: from solid/settings.yml)")
    a = ap.parse_args()

    fluid_files = sorted(glob.glob(os.path.join(a.run, "fluid", "vtu", "output_*.vtu")))
    stress_dir = os.path.join(a.run, "solid", "vtu_stress")
    has_stress = os.path.isdir(stress_dir)
    solid_files = sorted(glob.glob(os.path.join(stress_dir if has_stress else os.path.join(a.run, "solid", "vtu"),
                                                "output_*.vtu")))
    if not fluid_files or len(fluid_files) != len(solid_files):
        raise SystemExit("fluid/solid VTU files missing or not matching (%d / %d)"
                         % (len(fluid_files), len(solid_files)))
    l0 = a.l0
    if l0 is None:
        for line in open(os.path.join(a.run, "solid", "settings.yml")):
            if line.startswith("particleDistance:"):
                l0 = float(line.split(":")[1].split("#")[0])
    os.makedirs(a.out, exist_ok=True)

    (x0, x1), (y0, y1) = a.xlim, a.ylim
    height = int(round(a.width * (y1 - y0) / (x1 - x0)))
    height += height % 2  # even size for video encoders
    view = CreateView("RenderView")
    view.ViewSize = [a.width, height]
    view.Background = [1, 1, 1]
    try:
        view.UseColorPaletteForBackground = 0
    except AttributeError:
        pass
    view.OrientationAxesVisibility = 0

    fluid = XMLUnstructuredGridReader(FileName=[fluid_files[0]])
    water = threshold(fluid, FLUID, FLUID)
    walls = threshold(fluid, WALL, DUMMY)
    solid = XMLUnstructuredGridReader(FileName=[solid_files[0]])
    lifted = Transform(Input=solid)  # draw the solid above its mirror (wall) particles
    lifted.Transform.Translate = [0.0, 0.0, 0.01]

    r = a.radius * l0
    points(view, walls, r, color=[0.62, 0.62, 0.62])
    dw = points(view, water, r)
    ColorBy(dw, ("POINTS", "Pressure"))
    plut = GetColorTransferFunction("Pressure")
    plut.ApplyPreset("Cool to Warm", True)
    plut.RescaleTransferFunction(0.0, a.pmax)
    plut.AutomaticRescaleRangeMode = "Never"
    bar(plut, view, "Fluid pressure [Pa]", [0.03, 0.84], [i * a.pmax / 3 for i in range(4)])

    ds = points(view, lifted, r, color=None if has_stress else [0.15, 0.15, 0.15])
    if has_stress:
        ColorBy(ds, ("POINTS", "von Mises Stress"))
        slut = GetColorTransferFunction("von Mises Stress")
        slut.ApplyPreset("Inferno (matplotlib)", True)
        slut.RescaleTransferFunction(0.0, a.smax)
        slut.AutomaticRescaleRangeMode = "Never"
        bar(slut, view, "Plate von Mises stress [Pa]", [0.03, 0.70], [i * a.smax / 4 for i in range(5)])

    label = Text(Text="")
    tl = Show(label, view)
    tl.WindowLocation = "AnyLocation"
    tl.Position = [0.86, 0.92]
    tl.FontSize = 20
    tl.Color = [0.1, 0.1, 0.1]
    try:
        tl.TextScaleMode = "None"
    except AttributeError:
        pass

    # the first Render resets the camera, so set it afterwards
    Render(view)
    view.CameraParallelProjection = 1
    view.CameraPosition = [(x0 + x1) / 2, (y0 + y1) / 2, 1.0]
    view.CameraFocalPoint = [(x0 + x1) / 2, (y0 + y1) / 2, 0.0]
    view.CameraViewUp = [0, 1, 0]
    view.CameraParallelScale = (y1 - y0) / 2

    for i, (ff, sf) in enumerate(zip(fluid_files, solid_files)):
        fluid.FileName = [ff]
        solid.FileName = [sf]
        t = read_time(sf)
        label.Text = "t = %.3f s" % t if t is not None else ""
        Render(view)
        SaveScreenshot(os.path.join(a.out, "frame_%04d.png" % i), view, ImageResolution=[a.width, height])
    print("%d frames -> %s (%dx%d)" % (len(fluid_files), a.out, a.width, height))


if __name__ == "__main__":
    main()
