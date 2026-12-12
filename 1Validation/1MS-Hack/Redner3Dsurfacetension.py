"""Render the Hack et al. (2021) Fig. 3 cases from axisymmetric VTK snapshots.

    python3 render_3d_thick_outline.py                  # both cases
    python3 render_3d_thick_outline.py HackB --index 4  # one frame

Requires ParaView 6.x. Use pvpython directly, put it on PATH, or install
ParaView in /Applications on macOS.
"""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
import math
import os
import shutil
import sys

# These plots use OpenGL. Skip OSPRay's OpenVKL startup on macOS.
if sys.platform == "darwin":
    os.environ.setdefault("VTK_DISABLE_OSPRAY", "1")

try:
    import paraview.simple as pv
except ModuleNotFoundError as error:
    if error.name != "paraview" or Path(sys.executable).stem == "pvpython":
        raise
    pvpython = shutil.which("pvpython")
    if not pvpython and sys.platform == "darwin":
        apps = Path("/Applications").glob("ParaView*.app/Contents/bin/pvpython")
        pvpython = next((p for p in sorted(apps, reverse=True) if os.access(p, os.X_OK)), None)
    if not pvpython:
        raise SystemExit("Install ParaView or add its pvpython executable to PATH.")
    os.execv(pvpython, [str(pvpython), str(Path(__file__).resolve()), *sys.argv[1:]])


# Each pair is (dimensionless VTK time, experimental time in microseconds).
CASES = {
    "HackA": ("c", [
        (0, 0), (0.383393, 8), (0.479223, 10), (0.670769, 14), (0.8625, 18),
        (1.05415, 22), (1.24577, 26), (1.4375, 30), (2.0125, 42), (2.49179, 52),
    ]),
    "HackB": ("e", [
        (0, 0), (0.150704, 3.5), (0.301228, 7), (0.430385, 10), (0.537917, 12.5),
        (0.645625, 15), (0.731735, 17), (0.882321, 20.5), (1.03308, 24), (1.16208, 27),
    ]),
}
IMAGE_SIZE = [1700, 1050]
GAMMA_WATER = 1000 * (0.016367 + 0.007399 / 0.131824)  # mN/m, as in drop.c


def clean_vtk(source, dest):
    """Replace signed zeros and unreadable tiny/nonfinite legacy scalar values."""
    with source.open() as src, dest.open("w") as out:
        for line in src:
            try:
                value = float(line)
            except ValueError:
                pass  # Header or multi-value row.
            else:
                if not math.isfinite(value) or abs(value) < 1e-30:
                    line = "0\n"
            out.write(line)


def load_frames(vtk_dir, targets, tmp, index):
    files = {float(p.stem.split("-", 1)[1]): p for p in sorted(vtk_dir.glob("tecdata-*.vtk"))}
    if not files:
        raise ValueError(f"No tecdata-*.vtk files in {vtk_dir}")
    frames = []
    for i, (target, us) in enumerate(targets):
        nearest = min(files, key=lambda t: (abs(t - target), t))
        src = files[nearest]
        if (index is None or i == index) and abs(nearest - target) > 5e-5:
            raise ValueError(f"No VTK for t={target} in {vtk_dir}. Nearest is {src.name}")
        path = tmp / src.name
        if not path.exists():
            clean_vtk(src, path)
        frames.append((path, us))
    return frames


def frame_camera(reader, frames, view):
    """Use the same physical scale for all frames of this case, including --index."""
    liquid = pv.Threshold(Input=reader, Scalars=["POINTS", "f"], ThresholdMethod="Between",
                          LowerThreshold=0.5, UpperThreshold=1.0)
    axis_x = None
    bounds = []
    for path, _ in frames:
        reader.FileNames = [str(path)]
        reader.UpdatePipeline()
        xmin = reader.GetDataInformation().GetBounds()[0]
        if axis_x is None:
            axis_x = xmin
        if not math.isclose(xmin, axis_x, abs_tol=1e-10, rel_tol=0):
            raise ValueError(f"Symmetry axis moved in {path.name}")
        for name in ("f", "sigmaf"):
            if reader.GetPointDataInformation().GetArray(name) is None:
                raise ValueError(f"Missing {name} in {path.name}")
        liquid.UpdatePipeline()
        box = liquid.GetDataInformation().GetBounds()
        if all(math.isfinite(v) for v in box) and box[0] <= box[1]:
            bounds.append(box)
    pv.Delete(liquid)
    if not bounds:
        raise ValueError("No liquid found in the selected VTK files")

    radius = max(abs(x - axis_x) for box in bounds for x in box[:2])
    ymin, ymax = min(b[2] for b in bounds), max(b[3] for b in bounds)
    cy = (ymin + ymax) / 2
    height = max(1.12 * 2 * radius, 1.15 * (ymax - ymin) * IMAGE_SIZE[1] / IMAGE_SIZE[0])
    view.ViewSize = IMAGE_SIZE
    view.UseColorPaletteForBackground = 0
    view.Background = [1, 1, 1]
    view.OrientationAxesVisibility = 0
    view.InteractionMode = "3D"
    view.CameraPosition = [0, cy, 10]
    view.CameraFocalPoint = [0, cy, 0]
    view.CameraViewUp = [1, 0, 0]
    view.CameraParallelProjection = 1
    view.CameraParallelScale = height / 2
    return axis_x


def draw_droplet(reader, view, axis_x):
    gamma = pv.Calculator(Input=reader, ResultArrayName="gamma_mN_m",
                          Function=f"{GAMMA_WATER:.16g}*sigmaf")
    contour = pv.Contour(Input=gamma, ContourBy=["POINTS", "f"], Isosurfaces=[0.5],
                         PointMergeMethod="Uniform Binning")
    # Remove the artificial centreline and move the rotation axis to x=0.
    clip = pv.Clip(Input=contour, ClipType="Plane", Invert=0)
    clip.ClipType.Origin = [axis_x + 1e-9, 0, 0]
    clip.ClipType.Normal = [1, 0, 0]
    centred = pv.Transform(Input=clip)
    centred.Transform.Translate = [-axis_x, 0, 0]
    meridian = pv.ExtractSurface(Input=centred)

    surface = pv.RotationalExtrusion(Input=meridian, RotationAxis=[0, 1, 0],
                                     Angle=360, Resolution=128, Capping=1)
    normals = pv.SurfaceNormals(Input=surface, Splitting=0, FeatureAngle=180, Consistency=1)
    body = pv.Show(normals, view)
    body.ColorArrayName = [None, ""]
    body.AmbientColor = body.DiffuseColor = [0.90, 0.91, 0.92]
    body.Ambient = 0.22
    body.Diffuse = 0.78
    body.Specular = 0.62
    body.SpecularPower = 36

    # Reflect the meridian and overlay a dark halo and a surface-tension line.
    reflect = getattr(pv, "AxisAlignedReflect", None) or pv.Reflect
    outline = reflect(Input=meridian, CopyInput=1, ReflectAllInputArrays=1)
    outline.ReflectionPlane.Origin = [0, 0, 0]
    outline.ReflectionPlane.Normal = [1, 0, 0]
    back = pv.Transform(Input=outline)
    back.Transform.Translate = [0, 0, 0.015]
    halo = pv.Show(back, view)
    halo.ColorArrayName = [None, ""]
    halo.AmbientColor = halo.DiffuseColor = [0.08, 0.08, 0.08]
    halo.LineWidth = 82

    front = pv.Transform(Input=outline)
    front.Transform.Translate = [0, 0, 0.025]
    line = pv.Show(front, view)
    line.LineWidth = 72
    pv.ColorBy(line, ("POINTS", "gamma_mN_m"))
    lut = pv.GetColorTransferFunction("gamma_mN_m_hack2021_3d")
    lut.ColorSpace = "RGB"
    # Hack et al. (2021), Fig. 3. First column is surface tension in mN/m.
    lut.RGBPoints = [
        20, 161/255, 19/255,  46/255,
        30, 130/255, 37/255,  73/255,
        40,  99/255, 55/255, 100/255,
        50,  68/255, 73/255, 127/255,
        60,  37/255, 91/255, 155/255,
        70,   6/255, 109/255, 182/255,
    ]
    lut.RescaleTransferFunction(20, 70)
    line.LookupTable = lut
    line.SetScalarBarVisibility(view, False)


def render_case(case_dir, index):
    case = case_dir.name
    panel, targets = CASES[case]
    out = case_dir / "experiment_times_3d_gamma_outline_thick"
    out.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix="hack-3d-") as tmp:
        frames = load_frames(case_dir / "output", targets, Path(tmp), index)
        selected = frames if index is None else [frames[index]]
        reader = pv.LegacyVTKReader(FileNames=[str(frames[0][0])])
        view = pv.CreateView("RenderView")
        axis_x = frame_camera(reader, frames, view)
        reader.FileNames = [str(selected[0][0])]
        draw_droplet(reader, view, axis_x)
        for path, us in selected:
            reader.FileNames = [str(path)]
            view.Update()
            tag = f"{us:05.1f}".replace(".", "p")
            png = out / f"{case}_panel-{panel}_{tag}us_3d.png"
            pv.SaveScreenshot(str(png), view, ImageResolution=IMAGE_SIZE, TransparentBackground=1)
        pv.ResetSession()

    settings = f"""case {case}
geometry axisymmetric f=0.5 meridian revolved 360 degrees
body neutral light-gray Phong-like shading
composition hidden
surface_tension visible silhouette only
surface_tension_colormap Hack et al. 2021 Fig. 3, 20--70 mN/m
gamma_water_mN_per_m {GAMMA_WATER:.16g}
"""
    settings += "".join(f"{us:g} us <- {path.name}\n" for path, us in selected)
    (out / "render_settings.txt").write_text(settings, encoding="utf-8")
    print(f"Rendered {len(selected)} 3-D frame(s) for {case} to {out}", flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("case", nargs="?", choices=CASES, help="default: render both")
    parser.add_argument("--index", type=int, choices=range(10), metavar="0-9",
                        help="render one time per selected case")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    if root.name in CASES:
        root = root.parent
    if hasattr(pv, "DisableFirstRenderCameraReset"):
        pv.DisableFirstRenderCameraReset()
    else:
        pv._DisableFirstRenderCameraReset()
    for case in ([args.case] if args.case else CASES):
        render_case(root / case, args.index)


if __name__ == "__main__":
    main()
