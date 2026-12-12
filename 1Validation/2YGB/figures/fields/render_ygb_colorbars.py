#!/usr/bin/env python3
"""Generate standalone common colour bars for the four YGB cloud figures.

The limits are calculated with the same rule used by
render_ygb_paraview.py: each t*=3 case is sampled inside the drop-centred
2.1R crop, the 0.5--99.5 percentile range is found, and the envelope of the
four case ranges is used.  Thus every cloud figure and its standalone colour
bar use one common quantitative scale.
"""

from __future__ import annotations

from pathlib import Path
import json
import shutil
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np

from ygb_vtk_utils import (
    CASE_VTK_DIRS,
    VTK_SNAPSHOT,
    drop_geometry,
    read_legacy_vtk,
)


# ---------------------------------------------------------------------------
# Configuration: edit here; no command-line parameters are required.
# ---------------------------------------------------------------------------

ROOT = Path(__file__).resolve().parent
CASES_TO_PLOT = (0.1, 1.0, 10.0, 100.0)
CROP_R = 2.1
U0 = 0.066

OUTPUT_DIR = ROOT / "figures" / "colorbars"
FIGURE_SIZE = (2.2, 7.0)  # inches; vertical standalone colour bar
OUTPUT_DPI = 600
LABEL_SIZE = 30
TICK_SIZE = 23
BAR_OUTLINE_WIDTH = 1.8


def paraview_fast_colormap():
    """Sample ParaView's Fast preset with its actual Lab interpolation."""
    pvpython = Path('/Applications/ParaView-6.0.1.app/Contents/bin/pvpython')
    executable = str(pvpython) if pvpython.is_file() else shutil.which('pvpython')
    if not executable:
        raise RuntimeError('pvpython is required to reproduce the ParaView Fast color map')
    code = '''
import json
from paraview import servermanager
from vtkmodules.vtkRenderingCore import vtkColorTransferFunction
p = servermanager.vtkSMTransferFunctionPresets.GetInstance()
i = next(i for i in range(p.GetNumberOfPresets()) if p.GetPresetName(i) == "Fast")
points = json.loads(p.GetPresetAsString(i))["RGBPoints"]
lut = vtkColorTransferFunction()
lut.SetColorSpaceToLab()
for j in range(0, len(points), 4):
    lut.AddRGBPoint(*points[j:j + 4])
print(json.dumps([lut.GetColor(i / 1023.0) for i in range(1024)]))
'''
    samples = json.loads(subprocess.check_output([executable, '-c', code], text=True))
    return ListedColormap(samples, name='ParaView Fast')


def robust_range(values: np.ndarray, mask: np.ndarray, start_zero=False):
    selected = values[mask & np.isfinite(values)]
    if selected.size == 0:
        raise ValueError("No finite data were found inside the crop")
    if start_zero:
        low, high = 0.0, float(np.percentile(selected, 99.5))
    else:
        low, high = [float(v) for v in np.percentile(selected, [0.5, 99.5])]
    if np.isclose(low, high):
        high = low + max(abs(low), 1.0)*1.e-6
    return low, high


def case_ranges(vtk_file: Path):
    points, _, fields = read_legacy_vtk(vtk_file)
    radial = points[:, 0] - np.min(points[:, 0])
    axial = points[:, 1]
    f = np.clip(fields["f"], 0.0, 1.0)

    drop_x, radius = drop_geometry(axial, radial, f)
    r = radial/radius
    z = (axial - drop_x)/radius
    crop = (r <= CROP_R*1.02) & (np.abs(z) <= CROP_R*1.02)

    temperature = fields["temperature"]
    speed = np.hypot(fields["u_x"], fields["u_y"])/U0
    return (
        robust_range(temperature, crop),
        robust_range(speed, crop, start_zero=True),
    )


def common_ranges():
    temperature_ranges = []
    speed_ranges = []
    for alpha in CASES_TO_PLOT:
        vtk_file = CASE_VTK_DIRS[alpha] / VTK_SNAPSHOT
        if not vtk_file.is_file():
            raise FileNotFoundError(vtk_file)
        temperature_range, speed_range = case_ranges(vtk_file)
        temperature_ranges.append(temperature_range)
        speed_ranges.append(speed_range)

    return (
        (
            min(bounds[0] for bounds in temperature_ranges),
            max(bounds[1] for bounds in temperature_ranges),
        ),
        (0.0, max(bounds[1] for bounds in speed_ranges)),
    )


def save_colorbar(bounds, cmap, label: str, filename: str):
    fig = plt.figure(figsize=FIGURE_SIZE)
    axis = fig.add_axes([0.22, 0.06, 0.28, 0.90])
    scalar = ScalarMappable(norm=Normalize(*bounds), cmap=cmap)
    scalar.set_array([])
    colorbar = fig.colorbar(scalar, cax=axis, orientation="vertical")

    colorbar.set_label(label, fontsize=LABEL_SIZE, labelpad=14)
    colorbar.locator = MaxNLocator(nbins=6)
    formatter = ScalarFormatter(useMathText=True)
    formatter.set_powerlimits((-2, 2))
    colorbar.formatter = formatter
    colorbar.update_ticks()
    colorbar.ax.tick_params(
        direction="out", length=7, width=1.6, labelsize=TICK_SIZE,
    )
    colorbar.outline.set_linewidth(BAR_OUTLINE_WIDTH)
    colorbar.ax.yaxis.get_offset_text().set_size(TICK_SIZE)

    output = OUTPUT_DIR / filename
    fig.savefig(
        output, dpi=OUTPUT_DPI, transparent=True,
        bbox_inches="tight", pad_inches=0.04,
    )
    plt.close(fig)
    print(f"output={output}, range={bounds}")


def main():
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
        "mathtext.fontset": "stix",
    })
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    temperature_range, speed_range = common_ranges()

    # Exact three-point definition of ParaView's standard Cool to Warm map.
    cool_to_warm = LinearSegmentedColormap.from_list(
        "ParaView Cool to Warm",
        [
            (0.231373, 0.298039, 0.752941),
            (0.865003, 0.865003, 0.865003),
            (0.705882, 0.0156863, 0.149020),
        ],
        N=256,
    )

    save_colorbar(
        temperature_range, cool_to_warm, r"$T$",
        "YGB_temperature_common_colorbar.png",
    )
    save_colorbar(
        speed_range, paraview_fast_colormap(),
        r"$|\mathbf{u}|/U_0$",
        "YGB_speed_common_colorbar.png",
    )


if __name__ == "__main__":
    main()
