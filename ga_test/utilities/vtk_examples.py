# Copyright 2024-2027, Daniel Hug. All rights reserved.
# Licensed under the terms specified in LICENSE.txt file.
"""Pictures of the files ga_vtk_examples writes, drawn by ParaView.

    pvpython --force-offscreen-rendering vtk_examples.py <folder>

It reads the files in the folder and saves beside them

    vector_field.png     the flux density of two bar magnets as arrows, all of one length,
                         their color the magnitude
    bivector_field.png   the same field as bivectors: tiles whose area is the magnitude,
                         with an arrow for the orientation

both with the same field lines. Each picture is then read back: the script ends with 1 if
what it should show is not there. `cmake --build build --target ga_vtk_pictures` runs the
program and this script.
"""

import os
import sys

from paraview.simple import (
    Box, CreateView, Delete, GetColorTransferFunction, Glyph, OpenDataFile, Render,
    SaveScreenshot, Show, StreamTracer, Tube)
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOImage import vtkPNGReader

SIZE = [1600, 950]
GRAY, RED, PURPLE = [0.75, 0.75, 0.75], [0.85, 0.05, 0.05], [0.45, 0.20, 0.50]


def plain(display, color):
    """One color for everything the display shows."""
    display.ColorArrayName = [None, ""]
    display.DiffuseColor = display.AmbientColor = color
    display.Ambient, display.Diffuse = 0.45, 0.6


def magnets_and_field_lines(view, folder):
    # the magnets of vtk_examples.cpp, their north poles red
    for y, north in ((0.9, -1), (-0.9, 1)):
        body = Box(XLength=2.65, YLength=0.56, ZLength=0.56, Center=[-north * 0.275, y, 0])
        plain(Show(body, view), GRAY)
        pole = Box(XLength=0.55, YLength=0.56, ZLength=0.56, Center=[north * 1.325, y, 0])
        plain(Show(pole, view), RED)
    field = OpenDataFile(os.path.join(folder, "magnets.vti"))
    for x in (-1.72, 1.72):
        for y in (-0.9, 0.9):
            lines = StreamTracer(Input=field, SeedType="Line", Vectors=["POINTS", "b"])
            lines.SeedType.Point1 = [x, y - 0.35, 0]
            lines.SeedType.Point2 = [x, y + 0.35, 0]
            lines.SeedType.Resolution = 8
            lines.MaximumStreamlineLength = 20
            plain(Show(Tube(Input=lines, Radius=0.007), view), PURPLE)


def new_view():
    view = CreateView("RenderView")
    view.ViewSize = SIZE
    view.UseColorPaletteForBackground = 0
    view.Background = [1, 1, 1]
    view.OrientationAxesVisibility = 0
    return view


def save(view, file):
    Render(view)  # the first rendering places the camera itself
    view.CameraPosition = [1.5, -6.4, 5.4]
    view.CameraFocalPoint = [0.05, -0.15, 0]
    view.CameraViewUp = [0, 0, 1]
    view.CameraViewAngle = 31
    Render(view)
    SaveScreenshot(file, view, ImageResolution=SIZE)
    Delete(view)


def vector_field(folder):
    view = new_view()
    magnets_and_field_lines(view, folder)
    field = OpenDataFile(os.path.join(folder, "magnets_arrows.vti"))
    arrows = Glyph(Input=field, GlyphType="Arrow", GlyphMode="All Points")
    arrows.OrientationArray = ["POINTS", "b"]
    arrows.ScaleArray = ["POINTS", "shown"]  # one length, and none in the magnets
    arrows.ScaleFactor = 0.32
    display = Show(arrows, view)
    display.ColorArrayName = ["POINTS", "b"]
    table = GetColorTransferFunction("b")
    table.VectorMode = "Magnitude"
    table.RGBPoints = [
        0.003, 0.27, 0.00, 0.33,  # violet: 3 mT
        0.030, 0.13, 0.57, 0.55,  # green
        0.300, 0.99, 0.80, 0.10]  # yellow: 0.3 T
    table.UseLogScale = 1
    display.LookupTable = table
    display.Ambient, display.Diffuse = 0.3, 0.75
    file = os.path.join(folder, "vector_field.png")
    save(view, file)
    return file


def bivector_field(folder):
    view = new_view()
    magnets_and_field_lines(view, folder)
    tiles = OpenDataFile(os.path.join(folder, "magnets_tiles.vtp"))
    display = Show(tiles, view)
    # the colors of the file, as they are
    display.ColorArrayName = ["CELLS", "color"]
    display.MapScalars = 0
    display.Ambient, display.Diffuse = 0.55, 0.5
    file = os.path.join(folder, "bivector_field.png")
    save(view, file)
    return file


def share(file, condition):
    """The part of the picture's points whose (r, g, b) in 0 .. 255 meets the condition."""
    reader = vtkPNGReader()
    reader.SetFileName(file)
    reader.Update()
    rgb = vtk_to_numpy(reader.GetOutput().GetPointData().GetScalars()).astype(int)
    return condition(rgb[:, 0], rgb[:, 1], rgb[:, 2]).mean()


def main():
    folder = sys.argv[1]
    failures = []

    def check(file, what, condition, least):
        part = share(file, condition)
        print(f"{os.path.basename(file)}: {what} {100 * part:.2f} %")
        if part < least:
            failures.append(f"{file}: {what} covers less than {100 * least} %")

    file = vector_field(folder)
    check(file, "magnets' poles", lambda r, g, b: (r > 150) & (g < 60) & (b < 60), 0.005)
    check(file, "arrows, green", lambda r, g, b: (g > r + 25) & (g > b + 10), 0.002)
    check(file, "arrows, violet", lambda r, g, b: (b > g + 30) & (b > r + 5), 0.0005)
    file = bivector_field(folder)
    check(file, "magnets' poles", lambda r, g, b: (r > 150) & (g < 60) & (b < 60), 0.005)
    check(file, "orange sides", lambda r, g, b: (r > 150) & (g > 90) & (b < 70), 0.003)
    check(file, "blue sides", lambda r, g, b: (b > 120) & (r < 60), 0.003)
    for line in failures:
        print("MISSING", line)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
