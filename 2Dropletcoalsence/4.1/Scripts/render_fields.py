#!/usr/bin/env python3
"""Render one archived section with Z on the left and T on the right.

Every panel shares the same coordinate transformation, camera, and colour
ranges.  The render therefore preserves the absolute droplet size across MaT
and time.  Only liquid cells (f > 1e-3) are displayed.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import os
import shutil
import sys

if sys.platform == "darwin":
    os.environ.setdefault("VTK_DISABLE_OSPRAY", "1")
try:
    from paraview import servermanager
except ModuleNotFoundError as exc:
    if __name__ != "__main__" or exc.name != "paraview" or Path(sys.executable).stem == "pvpython":
        raise
    pv = os.getenv("PVPYTHON") or shutil.which("pvpython")
    if not pv and sys.platform == "darwin":
        apps = Path("/Applications").glob("ParaView*.app/Contents/bin/pvpython")
        pv = next((p for p in sorted(apps, reverse=True) if os.access(p, os.X_OK)), None)
    if not pv:
        raise SystemExit("Install ParaView or set PVPYTHON to its pvpython executable.")
    os.execv(pv, [str(pv), str(Path(__file__).resolve()), *sys.argv[1:]])

import numpy as np
from paraview.simple import (
    Calculator, ColorBy, Contour, CreateRenderView, GetColorTransferFunction,
    GetOpacityTransferFunction, OpenDataFile, Render, ResetSession,
    SaveScreenshot, Show, Threshold, _DisableFirstRenderCameraReset,
)

try:
    from vtkmodules.util.numpy_support import vtk_to_numpy
except ImportError:
    from vtk.util.numpy_support import vtk_to_numpy


ROOT = Path(__file__).resolve().parents[1]
CASES = (0, 300, 900)
TIMES = (0.0, 1.5, 3.0, 6.0, 9.0, 12.0, 15.0)
ZF, TF = "mixture_fraction_vis", "temperature_vis"
ZR = (0.0, 1.0)
IMAGE_SIZE = (2400, 4000)
LIQUID_F_MIN = 1.e-3

TR = None
OUTPUT = None
SAFE = None
CAMERA_HALF_HEIGHT = None


def tag(time: float) -> str:
    tenths = round(10.0 * time)
    return f"{tenths // 10:03d}p{tenths % 10}"


def source_file(case: int, time: float) -> Path:
    directory = ROOT / "VTK" / f"MaT{case}"
    source = directory / f"zhang2016_tmeda_wfna_tstar{tag(time)}.vtk"
    if not source.is_file():
        raise FileNotFoundError(source)
    return source


def sanitized_vtk(source: Path) -> Path:
    """Replace non-finite values only in visualisation fields in a temp copy."""
    OUTPUT.mkdir(parents=True, exist_ok=True)
    replacements = {ZF: ZR[0], TF: TR[0]}
    active_scalar = None
    with source.open("r", encoding="utf-8") as input_file, \
         SAFE.open("w", encoding="utf-8") as output_file:
        for line in input_file:
            stripped = line.lstrip()
            if stripped.startswith("SCALARS "):
                words = stripped.split()
                active_scalar = words[1] if len(words) > 1 else None
                output_file.write(line)
                continue
            replacement = replacements.get(active_scalar)
            if replacement is None or stripped.startswith("LOOKUP_TABLE "):
                output_file.write(line)
                continue
            words, changed = line.split(), False
            for index, word in enumerate(words):
                try:
                    value = float(word)
                except ValueError:
                    continue
                if not np.isfinite(value):
                    words[index] = f"{replacement:.17g}"
                    changed = True
            output_file.write(" ".join(words) + "\n" if changed else line)
    return SAFE


def radial_axis(reader) -> float:
    reader.UpdatePipeline()
    data = servermanager.Fetch(reader)
    points = data.GetPoints()
    if points is None:
        raise ValueError("VTK reader returned no point coordinates")
    return float(np.min(vtk_to_numpy(points.GetData())[:, 0]))


def liquid_only(reader):
    threshold = Threshold(registrationName="Liquid", Input=reader)
    threshold.Scalars = ["POINTS", "f"]
    try:
        threshold.ThresholdMethod = "Between"
    except Exception:
        pass
    threshold.LowerThreshold, threshold.UpperThreshold = LIQUID_F_MIN, 1.0
    return threshold


def mirrored(source, name: str, sign: float, axis: float):
    result = Calculator(registrationName=name, Input=source)
    result.AttributeType = "Point Data"
    result.ResultArrayName = name.replace(" ", "_")
    result.CoordinateResults = 1
    result.Function = (f"({sign:.1f}*(coordsX-({axis:.17g})))*iHat + "
                       "coordsY*jHat + coordsZ*kHat")
    return result


def basilisk_jet(bounds):
    low, high = bounds
    points = []
    for index in range(127):
        red = 0.0 if index <= 46 else (-0.03125*(index - 111) + 1.0
               if index >= 111 else (1.0 if index >= 78 else 0.03125*(index - 46)))
        green = 0.0 if index <= 14 or index >= 111 else (-0.03125*(index - 111)
                 if index >= 79 else (0.03125*(index - 14) if index <= 46 else 1.0))
        blue = 0.0 if index >= 79 else (-0.03125*(index - 79)
                if index >= 47 else (0.03125*(index - 14) + 1.0
                if index <= 14 else 1.0))
        value = low + (high - low)*index/126.0
        points.extend([value, float(np.clip(red, 0, 1)), float(np.clip(green, 0, 1)),
                       float(np.clip(blue, 0, 1))])
    return points


def configure_luts():
    z_lut = GetColorTransferFunction(ZF)
    z_lut.ColorSpace, z_lut.RGBPoints, z_lut.NanColor = "RGB", basilisk_jet(ZR), [1., 1., 1.]
    z_lut.RescaleTransferFunction(*ZR)
    GetOpacityTransferFunction(ZF).RescaleTransferFunction(*ZR)
    t_lut = GetColorTransferFunction(TF)
    t_lut.ApplyPreset("Cool to Warm", True)
    t_lut.NanColor = [1., 1., 1.]
    t_lut.RescaleTransferFunction(*TR)
    GetOpacityTransferFunction(TF).RescaleTransferFunction(*TR)


def show_cloud(source, view, field: str):
    display = Show(source, view)
    display.Representation = "Surface"
    ColorBy(display, ("POINTS", field))
    display.SetScalarBarVisibility(view, False)


def show_interface(source, view, name: str):
    contour = Contour(registrationName=name, Input=source)
    contour.ContourBy, contour.Isosurfaces = ["POINTS", "f"], [0.5]
    display = Show(contour, view)
    display.Representation = "Surface"
    display.ColorArrayName = [None, ""]
    display.DiffuseColor = display.AmbientColor = [0., 0., 0.]
    display.LineWidth = 4.0


def render_one(case_name: str, source: Path):
    _DisableFirstRenderCameraReset()
    reader = OpenDataFile(str(sanitized_vtk(source)))
    if reader is None:
        raise RuntimeError(f"ParaView cannot open {source}")
    axis = radial_axis(reader)
    liquid = liquid_only(reader)
    left = mirrored(liquid, "Left mixture fraction", -1.0, axis)
    right = mirrored(liquid, "Right temperature", 1.0, axis)
    view = CreateRenderView()
    view.ViewSize, view.Background, view.OrientationAxesVisibility = list(IMAGE_SIZE), [1., 1., 1.], 0
    view.CameraParallelProjection = 1
    view.CameraPosition, view.CameraFocalPoint, view.CameraViewUp = [0., 0., 10.], [0., 0., 0.], [0., 1., 0.]
    view.CameraParallelScale = CAMERA_HALF_HEIGHT
    show_cloud(left, view, ZF)
    show_cloud(right, view, TF)
    configure_luts()
    show_interface(left, view, "Left interface")
    show_interface(right, view, "Right interface")
    Render(view)
    output_dir = OUTPUT / case_name
    output_dir.mkdir(parents=True, exist_ok=True)
    temperature_tag = f"{TR[0]:.0f}_{TR[1]:.0f}K"
    output = output_dir / f"{source.stem}_Zleft_T{temperature_tag}right.png"
    SaveScreenshot(str(output), view, ImageResolution=list(IMAGE_SIZE),
                   TransparentBackground=1, CompressionLevel="0")
    print(f"case={case_name}, input={source.name}, output={output}")
    ResetSession()
    SAFE.unlink(missing_ok=True)


def main():
    global TR, OUTPUT, SAFE, CAMERA_HALF_HEIGHT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=CASES)
    parser.add_argument("--time", type=float, choices=TIMES)
    args = parser.parse_args()
    TR = (298.0, 310.0)
    CAMERA_HALF_HEIGHT = 1.90
    OUTPUT = ROOT / "figure" / "field_images"
    SAFE = OUTPUT / "_sanitized_current.vtk"
    for case in CASES if args.case is None else (args.case,):
        for time in TIMES if args.time is None else (args.time,):
            render_one(f"MaT{case}", source_file(case, time))


if __name__ == "__main__":
    main()
