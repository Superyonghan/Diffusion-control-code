#!/usr/bin/env python3
"""Render PRL Fig. 2(b) composition snapshots with python3 or pvpython."""

import os
from pathlib import Path
import shutil
import sys

# Use OpenGL on macOS and let regular Python find ParaView when needed.
if sys.platform == "darwin":
    os.environ.setdefault("VTK_DISABLE_OSPRAY", "1")

try:
    import paraview.simple as pv
except ModuleNotFoundError as error:
    if (__name__ != "__main__" or error.name != "paraview"
            or Path(sys.executable).stem == "pvpython"):
        raise
    pvpython = shutil.which("pvpython")
    if pvpython is None and sys.platform == "darwin":
        apps = Path("/Applications").glob("ParaView*.app/Contents/bin/pvpython")
        pvpython = next((p for p in sorted(apps, reverse=True) if os.access(p, os.X_OK)), None)
    if pvpython is None:
        raise SystemExit("Install ParaView or add its pvpython executable to PATH.")
    os.execv(pvpython, [str(pvpython), str(Path(__file__).resolve()), *sys.argv[1:]])


ROOT = Path(__file__).resolve().parents[1]
LEVELS = (8, 9, 10, 11)
IMAGE_SIZE = [2400, 1600]
CAMERA_HALF_HEIGHT = 1.65
INTERFACE_WIDTH = 4.0
LIQUID_F_ISO = 0.5


def set_basilisk_jet():
    """Use the same 127-colour Basilisk jet scale for every frame."""
    def channel(i, start, end):
        return max(0., min(1., (i - start) / 32, (end - i) / 32))

    points = []
    for i in range(127):
        points.extend([i / 126, channel(i, 46, 143), channel(i, 14, 111), channel(i, -18, 79)])
    lut = pv.GetColorTransferFunction("C1")
    lut.ColorSpace = "RGB"
    lut.RGBPoints = points
    lut.NanColor = [1, 1, 1]
    lut.RescaleTransferFunction(0, 1)


def show_half(view, concentration, axis, sign):
    # Gerris stores axial position as -Y and radial distance as X - axis.
    half = pv.Calculator(Input=concentration, CoordinateResults=1,
                         Function=f"(-coordsY)*iHat + ({sign}*(coordsX-({axis})))*jHat + coordsZ*kHat")
    liquid = pv.Clip(Input=half, ClipType="Scalar", Scalars=["POINTS", "f"],
                     Value=LIQUID_F_ISO, Invert=0)
    fill = pv.Show(liquid, view, Representation="Surface")
    pv.ColorBy(fill, ("POINTS", "C1"))
    fill.SetScalarBarVisibility(view, False)

    # Trace the interface on the unclipped mesh so both sides of f=0.5 are available.
    interface = pv.Contour(Input=half, ContourBy=["POINTS", "f"], Isosurfaces=[LIQUID_F_ISO])
    edge = pv.Show(interface, view, Representation="Surface")
    edge.ColorArrayName = [None, ""]
    edge.DiffuseColor = edge.AmbientColor = [0, 0, 0]
    edge.LineWidth = INTERFACE_WIDTH


def render_snapshot(vtk_file, output_dir):
    pv._DisableFirstRenderCameraReset()
    reader = pv.OpenDataFile(str(vtk_file))
    if reader is None:
        raise RuntimeError(f"Cannot open {vtk_file}")
    reader.UpdatePipeline()
    axis = reader.GetDataInformation().GetBounds()[0]
    # The transported scalar is comp = f*C1. Protect gas cells against division by zero.
    concentration = pv.Calculator(Input=reader, ResultArrayName="C1",
                                  Function="min(1,max(0,comp/(f+1e-12)))")

    view = pv.CreateRenderView()
    view.ViewSize = IMAGE_SIZE
    view.Background = [1, 1, 1]
    view.OrientationAxesVisibility = 0
    view.CameraParallelProjection = 1
    view.CameraPosition = [0, 0, 10]
    view.CameraFocalPoint = [0, 0, 0]
    view.CameraViewUp = [0, 1, 0]
    view.CameraParallelScale = CAMERA_HALF_HEIGHT

    for sign in (1, -1):
        show_half(view, concentration, axis, sign)
    set_basilisk_jet()
    pv.Render(view)
    time_index = int(vtk_file.stem.split("-")[-1])
    output = output_dir / f"prl_fig2b_C1_t{time_index:03d}.png"
    pv.SaveScreenshot(str(output), view, ImageResolution=IMAGE_SIZE,
                      TransparentBackground=1, CompressionLevel="9")
    print(f"{vtk_file.name} -> {output}")
    pv.ResetSession()


def main():
    for level in LEVELS:
        source = ROOT / "data" / "vtk" / f"Level{level}"
        output = ROOT / "figures" / "composition" / f"Level{level}"
        files = sorted(source.glob("field-*.vtk"))
        if not files:
            raise FileNotFoundError(f"No field-*.vtk files in {source}")
        output.mkdir(parents=True, exist_ok=True)
        for vtk_file in files:
            render_snapshot(vtk_file, output)
        print(f"Level {level}: rendered {len(files)} snapshots.")


if __name__ == "__main__":
    main()
