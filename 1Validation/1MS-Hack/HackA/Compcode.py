"""Render mirrored liquid composition and interface tension at experimental times.

    python3 render_experiment_times_comp_gamma.py [vtk_dir] [--show-colorbar]

Python 3 uses the local ParaView installation when needed.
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
    if pvpython is None and sys.platform == "darwin":
        candidates = Path("/Applications").glob("ParaView*.app/Contents/bin/pvpython")
        pvpython = next((p for p in sorted(candidates, reverse=True) if os.access(p, os.X_OK)), None)
    if pvpython is None:
        raise SystemExit("Install ParaView or add its pvpython executable to PATH.")
    os.execv(pvpython, [str(pvpython), str(Path(__file__).resolve()), *sys.argv[1:]])


CASE_DIR = Path(__file__).resolve().parent
# Each pair is (dimensionless time in the VTK filename, experimental time in µs).
CASES = {
    "hacka": ("c", [
        (0, 0), (0.383393, 8), (0.479223, 10), (0.670769, 14), (0.8625, 18),
        (1.05415, 22), (1.24577, 26), (1.4375, 30), (2.0125, 42), (2.49179, 52),
    ]),
    "hackb": ("e", [
        (0, 0), (0.150704, 3.5), (0.301228, 7), (0.430385, 10), (0.537917, 12.5),
        (0.645625, 15), (0.731735, 17), (0.882321, 20.5), (1.03308, 24), (1.16208, 27),
    ]),
}
IMAGE_SIZE = [1700, 1050]
INTERFACE_WIDTH = 28.0
HALO_WIDTH = 32.0
GAMMA_WATER = 1000.0 * (0.016367 + 0.007399 / 0.131824)  # mN/m, same fit as drop.c


def select_frames(vtk_dir, targets):
    files = {float(p.stem.removeprefix("tecdata-")): p for p in sorted(vtk_dir.glob("tecdata-*.vtk"))}
    if not files:
        raise ValueError(f"No tecdata-*.vtk files in {vtk_dir}")
    frames = []
    for target, time_us in targets:
        nearest = min(files, key=lambda t: (abs(t - target), t))
        if abs(nearest - target) > 5e-5:
            raise ValueError(f"No VTK for t={target} in {vtk_dir}. Nearest is {files[nearest].name}")
        frames.append((files[nearest], time_us))
    return frames


def clean_vtk(source, directory):
    """Normalize single-value lines that the legacy VTK reader can misread."""
    dest = directory / source.name
    with source.open() as src, dest.open("w") as out:
        for line in src:
            try:
                value = float(line)
            except ValueError:
                pass  # Header or multi-value row. Copy verbatim.
            else:
                if not math.isfinite(value) or abs(value) < 1e-30:
                    line = "0\n"
            out.write(line)
    return dest


def liquid_cells(source):
    return pv.Threshold(Input=source, Scalars=["POINTS", "f"], ThresholdMethod="Between",
                        LowerThreshold=0.5, UpperThreshold=1.0)


def common_view(reader, paths):
    """Frame the union of all ten liquid sections at a fixed physical scale."""
    liquid = liquid_cells(reader)
    bounds = []
    axis_x = None
    for path in paths:
        reader.FileNames = [str(path)]
        reader.UpdatePipeline()
        xmin = reader.GetDataInformation().GetBounds()[0]
        if axis_x is None:
            axis_x = xmin
        if not math.isclose(axis_x, xmin, rel_tol=0, abs_tol=1e-10):
            raise ValueError(f"Symmetry axis moved in {path.name}")
        for name in ("f", "comp", "sigmaf"):
            if reader.GetPointDataInformation().GetArray(name) is None:
                raise ValueError(f"Missing {name} in {path.name}")
        liquid.UpdatePipeline()
        frame_bounds = liquid.GetDataInformation().GetBounds()
        if all(math.isfinite(v) for v in frame_bounds) and frame_bounds[0] <= frame_bounds[1]:
            bounds.append(frame_bounds)
    pv.Delete(liquid)
    if not bounds:
        raise ValueError("Could not find the liquid in the selected VTK files")

    radius = max(abs(x - axis_x) for b in bounds for x in b[:2])
    ymin = min(b[2] for b in bounds)
    ymax = max(b[3] for b in bounds)
    cy = (ymin + ymax) / 2
    # Collision axis is horizontal on screen. Leave 7.5% padding on each side.
    height = 1.15 * max(2 * radius, (ymax - ymin) * IMAGE_SIZE[1] / IMAGE_SIZE[0])
    view = pv.CreateView("RenderView")
    view.ViewSize = IMAGE_SIZE
    view.UseColorPaletteForBackground = 0
    view.Background = [1, 1, 1]
    view.OrientationAxesVisibility = 0
    view.InteractionMode = "2D"
    view.CameraPosition = [axis_x, cy, 10]
    view.CameraFocalPoint = [axis_x, cy, 0]
    view.CameraViewUp = [1, 0, 0]
    view.CameraParallelProjection = 1
    view.CameraParallelScale = height / 2
    return view, axis_x


def mirror(source, axis_x):
    # ParaView 6.1 exposes the axis-aligned filter under its new name.
    reflect = getattr(pv, "AxisAlignedReflect", None) or pv.Reflect
    full = reflect(Input=source, CopyInput=1, ReflectAllInputArrays=1)
    full.ReflectionPlane.Origin = [axis_x, 0, 0]
    full.ReflectionPlane.Normal = [1, 0, 0]
    return full


def basilisk_jet_points():
    """Basilisk's 127-point jet map. Each RGB channel rises/falls over 32 steps."""
    def channel(index, start, end):
        return max(0.0, min(1.0, (index - start) / 32, (end - index) / 32))

    points = []
    for i in range(127):
        points.extend([i / 126, channel(i, 46, 143), channel(i, 14, 111), channel(i, -18, 79)])
    return points


def prepare_plot(reader, view, axis_x, show_colorbar):
    comp = pv.Calculator(Input=reader, ResultArrayName="composition_vis",
                         Function="min(1,max(0,comp/(f+1e-12)))")
    gamma = pv.Calculator(Input=comp, ResultArrayName="gamma_mN_m",
                          Function=f"{GAMMA_WATER:.16g}*sigmaf")

    surface = mirror(pv.ExtractSurface(Input=liquid_cells(gamma)), axis_x)
    fill = pv.Show(surface, view)
    pv.ColorBy(fill, ("POINTS", "composition_vis"))
    jet = pv.GetColorTransferFunction("composition_vis_experiment")
    jet.ColorSpace = "RGB"
    jet.RGBPoints = basilisk_jet_points()
    jet.NanColor = [1, 1, 1]
    jet.RescaleTransferFunction(0, 1)
    fill.LookupTable = jet
    fill.SetScalarBarVisibility(view, False)

    # Clip the artificial centreline before reflecting the free surface.
    contour = pv.Contour(Input=gamma, ContourBy=["POINTS", "f"], Isosurfaces=[0.5],
                         PointMergeMethod="Uniform Binning")
    clip = pv.Clip(Input=contour, ClipType="Plane", Invert=0)
    clip.ClipType.Origin = [axis_x + 1e-9, 0, 0]
    clip.ClipType.Normal = [1, 0, 0]
    outline = mirror(clip, axis_x)

    # Draw black behind the coloured line so the interface remains legible in print.
    back = pv.Transform(Input=outline)
    back.Transform.Translate = [0, 0, 0.01]
    halo = pv.Show(back, view)
    halo.LineWidth = HALO_WIDTH
    halo.ColorArrayName = [None, ""]
    halo.AmbientColor = halo.DiffuseColor = [0, 0, 0]

    front = pv.Transform(Input=outline)
    front.Transform.Translate = [0, 0, 0.02]
    edge = pv.Show(front, view)
    edge.LineWidth = INTERFACE_WIDTH
    pv.ColorBy(edge, ("POINTS", "gamma_mN_m"))
    lut = pv.GetColorTransferFunction("gamma_mN_m_hack2021")
    lut.ColorSpace = "RGB"
    # Hack et al. (2021), Fig. 3. First column is gamma in mN/m.
    lut.RGBPoints = [
        20, 161/255, 19/255, 46/255,   30, 130/255, 37/255, 73/255,
        40,  99/255, 55/255, 100/255,  50,  68/255, 73/255, 127/255,
        60,  37/255, 91/255, 155/255,  70,   6/255, 109/255, 182/255,
    ]
    lut.RescaleTransferFunction(20, 70)
    edge.LookupTable = lut
    edge.SetScalarBarVisibility(view, show_colorbar)
    if show_colorbar:
        bar = pv.GetScalarBar(lut, view)
        bar.Title = "gamma"
        bar.ComponentTitle = "mN/m"
        bar.Orientation = "Horizontal"
        bar.WindowLocation = "Upper Center"


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("vtk_dir", nargs="?", type=Path, default=CASE_DIR / "output")
    parser.add_argument("--show-colorbar", action="store_true")
    args = parser.parse_args()
    case = CASE_DIR.name.lower()
    if case not in CASES:
        parser.error("Place this script in HackA or HackB")
    panel, targets = CASES[case]
    frames = select_frames(args.vtk_dir, targets)
    out = CASE_DIR / "experiment_times_comp_gamma"
    out.mkdir(exist_ok=True)

    if hasattr(pv, "DisableFirstRenderCameraReset"):
        pv.DisableFirstRenderCameraReset()
    else:
        pv._DisableFirstRenderCameraReset()
    with TemporaryDirectory(prefix="hack-vtk-") as tmp:
        paths = [clean_vtk(src, Path(tmp)) for src, _ in frames]
        reader = pv.LegacyVTKReader(FileNames=[str(paths[0])])
        view, axis_x = common_view(reader, paths)
        reader.FileNames = [str(paths[0])]
        prepare_plot(reader, view, axis_x, args.show_colorbar)
        for path, (_, time_us) in zip(paths, frames):
            reader.FileNames = [str(path)]
            view.Update()
            tag = f"{time_us:05.1f}".replace(".", "p")
            png = out / f"Hack{case[-1].upper()}_panel-{panel}_{tag}us.png"
            pv.SaveScreenshot(str(png), view, ImageResolution=IMAGE_SIZE, TransparentBackground=1)

    settings = f"""case {case}
experimental_panel {panel}
composition physical_C=clamp(comp/f,0,1)
composition_colormap exact Basilisk jet, range 0--1
surface_tension_colormap Hack et al. 2021 Fig. 3, range 20--70 mN/m
gamma_water_mN_per_m {GAMMA_WATER:.16g}
full_drop reflection_axis_x {axis_x:.16g}
interface Contour(f=0.5), axial segment clipped, line_width {INTERFACE_WIDTH}, black_halo_width {HALO_WIDTH}
"""
    settings += "".join(f"{us:g} us <- {p.name}\n" for p, us in frames)
    (out / "render_settings.txt").write_text(settings, encoding="utf-8")
    print(f"Rendered {len(frames)} panel ({panel}) images to {out}")


if __name__ == "__main__":
    main()
