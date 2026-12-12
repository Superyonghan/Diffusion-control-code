"""Render the four steady YGB fields: temperature (left), speed (right), velocity arrows.

Run with Python 3 or pvpython. Fields are saved beside this file and their
two shared colour bars in the sibling colorbars directory.
Requires ParaView with NumPy, Matplotlib and Pillow (included in macOS ParaView 6.1.1).
"""

from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import shutil
import sys

try:
    from paraview import servermanager, simple as pv
except ModuleNotFoundError as error:
    if error.name != "paraview" or Path(sys.executable).stem == "pvpython":
        raise
    pvpython = shutil.which("pvpython")
    if not pvpython and sys.platform == "darwin":
        apps = Path("/Applications").glob("ParaView*.app/Contents/bin/pvpython")
        pvpython = next((p for p in sorted(apps, reverse=True) if os.access(p, os.X_OK)), None)
    if not pvpython:
        raise SystemExit("Install ParaView and add its pvpython executable to PATH.")
    os.execv(pvpython, [str(pvpython), "--no-mpi", str(Path(__file__).resolve()), *sys.argv[1:]])

import matplotlib.tri as mtri
from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np
from PIL import Image
from vtkmodules.util.numpy_support import vtk_to_numpy


OUTPUT = Path(__file__).resolve().parent
YGB = OUTPUT.parents[1]
CASES = {0.1: "alpha_0p1", 1.0: "alpha_1", 10.0: "alpha_10", 100.0: "alpha_100"}
SNAPSHOT = "ygb_tstar_3.00.vtk"
U0 = 0.066
CROP = 2.1                    # visible half-width in drop radii
CAMERA_SCALE = 1.06 * CROP    # half-height in drop radii
IMAGE_SIZE = (4000, 3200)
ARROW_LENGTH = 0.20           # drop radii


@dataclass
class Snapshot:
    reader: object
    geometry: tuple
    vectors: tuple
    temperature_range: np.ndarray
    speed_max: float


def read_case(path):
    if not path.is_file():
        raise FileNotFoundError(path)
    reader = pv.LegacyVTKReader(FileNames=[str(path)])
    data = servermanager.Fetch(reader)
    points = vtk_to_numpy(data.GetPoints().GetData())
    fields = data.GetPointData()

    def values(name):
        array = fields.GetArray(name)
        if array is None:
            raise ValueError(f"Missing point field {name!r} in {path}")
        return vtk_to_numpy(array)

    # VTK x is radial, VTK y is axial, and f < 0.5 identifies the drop.
    axis = float(points[:, 0].min())
    radial, axial = points[:, 0] - axis, points[:, 1]
    inside = values("f") < 0.5
    if not np.any(inside):
        raise ValueError(f"No drop found in {path}")
    lo, hi = float(axial[inside].min()), float(axial[inside].max())
    centre = (lo + hi) / 2
    radius = ((hi - lo) / 2 + float(np.ptp(radial[inside]))) / 2
    if radius <= 0:
        raise ValueError(f"Invalid drop radius in {path}")
    r, z = radial / radius, (axial - centre) / radius
    ur, uz = values("u_x"), values("u_y")

    # Each case contributes its percentiles to a single pair of shared colour scales.
    crop = (r <= 1.02 * CROP) & (np.abs(z) <= 1.02 * CROP)
    temp, speed = values("temperature")[crop], np.hypot(ur[crop], uz[crop]) / U0
    trange = np.percentile(temp[np.isfinite(temp)], [0.5, 99.5])
    vmax = np.percentile(speed[np.isfinite(speed)], 99.5)
    return Snapshot(reader, (axis, centre, radius), (r, z, ur, uz), trange, vmax)


def render_cloud(reader, geometry, temp_range, speed_range, destination):
    axis, centre, radius = geometry
    view = pv.CreateRenderView()
    view.ViewSize = list(IMAGE_SIZE)
    view.Background = [1, 1, 1]
    view.OrientationAxesVisibility = 0
    view.CameraParallelProjection = 1
    view.CameraPosition = [0, 0, 10]
    view.CameraFocalPoint = [0, 0, 0]
    view.CameraViewUp = [0, 1, 0]
    view.CameraParallelScale = CAMERA_SCALE

    speed = pv.Calculator(Input=reader, ResultArrayName="speed_U0",
                          Function=f"sqrt(u_x*u_x + u_y*u_y)/({U0:.17g})")
    for sign, field, palette, bounds in [
        (-1, "temperature", "Cool to Warm", temp_range),
        (+1, "speed_U0", "Fast", speed_range),
    ]:
        coords = pv.Calculator(Input=speed, ResultArrayName="drop_coordinates", CoordinateResults=1)
        coords.Function = (f"({sign}*(coordsX-({axis:.17g}))/({radius:.17g}))*iHat + "
                           f"((coordsY-({centre:.17g}))/({radius:.17g}))*jHat + coordsZ*kHat")
        display = pv.Show(coords, view)
        pv.ColorBy(display, ("POINTS", field))
        lut = pv.GetColorTransferFunction(field)
        lut.ApplyPreset(palette, True)
        lut.RescaleTransferFunction(*bounds)
        display.SetScalarBarVisibility(view, False)
        contour = pv.Contour(Input=coords, ContourBy=["POINTS", "f"], Isosurfaces=[0.5])
        black_line(contour, view, width=4)

    divider = pv.Line(Point1=[0, -CROP, 0], Point2=[0, CROP, 0])
    black_line(divider, view, width=2)
    pv.Render(view)
    pv.SaveScreenshot(str(destination), view, ImageResolution=list(IMAGE_SIZE), TransparentBackground=0)
    pv.Delete(view)


def black_line(source, view, width):
    line = pv.Show(source, view)
    line.ColorArrayName = [None, ""]
    line.AmbientColor = line.DiffuseColor = [0, 0, 0]
    line.LineWidth = width


def draw_arrows(cloud, vectors, output):
    r, z, ur, uz = vectors
    near = (r <= 1.04 * CROP) & (np.abs(z) <= 1.04 * CROP)
    tri = mtri.Triangulation(r[near], z[near])
    # Match the published arrow locations. Only the radial velocity changes sign on reflection.
    x, y = np.meshgrid(np.linspace(-0.96*CROP, 0.96*CROP, 381)[::24],
                       np.linspace(-CROP, CROP, 320)[::20])
    u = np.sign(x) * mtri.LinearTriInterpolator(tri, ur[near]/U0)(np.abs(x), y).filled(np.nan)
    v = mtri.LinearTriInterpolator(tri, uz[near]/U0)(np.abs(x), y).filled(np.nan)
    magnitude = np.hypot(u, v)
    keep = np.isfinite(magnitude) & (magnitude > 1e-10)

    with Image.open(cloud) as image:
        background = image.convert("RGBA")
    w, h = background.size
    halfwidth = CAMERA_SCALE * w / h
    fig = Figure(figsize=(w/200, h/200), dpi=200, facecolor="none")
    canvas = FigureCanvasAgg(fig)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(-halfwidth, halfwidth), ylim=(-CAMERA_SCALE, CAMERA_SCALE),
                      aspect="equal", frameon=False)
    ax.axis("off")
    ax.quiver(x[keep], y[keep], ARROW_LENGTH*u[keep]/magnitude[keep], ARROW_LENGTH*v[keep]/magnitude[keep],
              color="white", angles="xy", scale_units="xy", scale=1, width=0.002,
              headwidth=4, headlength=5, headaxislength=4.2, pivot="mid")
    canvas.draw()
    arrows = Image.fromarray(np.asarray(canvas.buffer_rgba()))
    result = Image.alpha_composite(background, arrows).convert("RGB")
    half_crop = CROP * h / (2 * CAMERA_SCALE)
    result.crop((round(w/2-half_crop), 0, round(w/2+half_crop), h)).save(output, compress_level=1)


def save_colorbar(field, bounds, label, output):
    """Sample the very same ParaView transfer function that colours the fields."""
    transfer = pv.GetColorTransferFunction(field).GetClientSideObject()
    colors = np.empty((1024, 3))
    for value, rgb in zip(np.linspace(*bounds, len(colors)), colors):
        transfer.GetColor(float(value), rgb)
    scalar = ScalarMappable(norm=Normalize(*bounds), cmap=ListedColormap(colors))
    with rc_context({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
                     "mathtext.fontset": "stix"}):
        fig = Figure(figsize=(2.2, 7))
        FigureCanvasAgg(fig)
        ax = fig.add_axes([0.22, 0.06, 0.28, 0.90])
        formatter = ScalarFormatter(useMathText=True)
        formatter.set_powerlimits((-2, 2))
        bar = fig.colorbar(scalar, cax=ax, ticks=MaxNLocator(nbins=6), format=formatter)
        bar.set_label(label, fontsize=30, labelpad=14)
        bar.outline.set_linewidth(1.8)
        ax.tick_params(direction="out", length=7, width=1.6, labelsize=23)
        ax.yaxis.get_offset_text().set_size(23)
        fig.savefig(output, dpi=600, transparent=True, bbox_inches="tight", pad_inches=0.04)
    print(output, flush=True)


def main():
    pv._DisableFirstRenderCameraReset()
    cases = {alpha: read_case(YGB / folder / "output" / SNAPSHOT) for alpha, folder in CASES.items()}
    temp_range = (min(case.temperature_range[0] for case in cases.values()),
                  max(case.temperature_range[1] for case in cases.values()))
    speed_range = (0, max(case.speed_max for case in cases.values()))
    with TemporaryDirectory(prefix="ygb-fields-") as tmp:
        cloud = Path(tmp) / "cloud.png"
        for alpha, case in cases.items():
            render_cloud(case.reader, case.geometry, temp_range, speed_range, cloud)
            tag = str(alpha).replace(".", "p")
            output = OUTPUT / f"YGB_alpha_{tag}_tstar_3.00_vectors_both.png"
            draw_arrows(cloud, case.vectors, output)
            print(output, flush=True)
    colorbars = OUTPUT.parent / "colorbars"
    colorbars.mkdir(exist_ok=True)
    save_colorbar("temperature", temp_range, r"$T$", colorbars / "YGB_temperature_common_colorbar.png")
    save_colorbar("speed_U0", speed_range, r"$|\mathbf{u}|/U_0$", colorbars / "YGB_speed_common_colorbar.png")


if __name__ == "__main__":
    main()
