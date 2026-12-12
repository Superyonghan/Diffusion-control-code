#!/usr/bin/env python3
"""Extract the Hack et al. Fig. 12 spreading front from legacy ASCII VTK.

The script is deliberately independent of VTK/PyVista.  It only needs NumPy
and Matplotlib and reads the VTK files produced from the Basilisk/GFS output.

Run from the project root with python3 Scripts/extract_fronts.py.
Read VTK/2 and VTK/5, write the coordinate CSVs and front diagnostics
to data/, and save the two front-identification plots in figure/.
Run Scripts/plot.py to draw the final plot from the two coordinate CSVs.

The GFS-to-VTK conversion used for these files swaps the Basilisk axial and
radial coordinates and shifts the radial axis.  ``--layout auto`` detects and
corrects this from the liquid footprint.  Use ``--layout native`` only for a
VTK file whose first coordinate is already z and second coordinate is r.
"""

from __future__ import annotations

import argparse
import csv
import gc
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, NamedTuple, Optional, Sequence, Tuple, Union

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# Hack et al. Fig. 12 simplified-model parameters.
R_PHYS = 35.0e-6
RHO_PHYS = 1000.0
MU_PHYS = 1.0e-3
SIGMA1_PHYS = 20.0e-3
OH1 = MU_PHYS/math.sqrt(RHO_PHYS*SIGMA1_PHYS*R_PHYS)

# Geometry used by the two Basilisk validation cases.
DROP_RADIUS = 1.0
NECK0 = 0.05
HIGH_SIGMA_CENTRE = math.sqrt(DROP_RADIUS**2 - NECK0**2)
THETA_BRIDGE = math.asin(NECK0/DROP_RADIUS)

PROJECT = Path(__file__).resolve().parents[1]
# Folder names are sigma2/sigma1. The scaling uses gamma_tilde = ratio - 1.
CASE_GAMMA_TILDE = {str(ratio): ratio - 1.0 for ratio in (2, 5)}


def coordinate_csv(directory: Path, case: str) -> Path:
    return directory / f"sigma2_over_sigma1_{case}.csv"


class ScalingPoint(NamedTuple):
    t_hat: float
    length_hat: float


TIME_RE = re.compile(r"tau1-(\d+)\.vtk$")


@dataclass
class FrontResult:
    case: str
    gamma_tilde: float
    vtk_file: str
    t_tau1: float
    t_hat: float
    theta_front: float
    length_over_r: float
    length_hat: float
    theta_1e4: float
    theta_1e2: float
    theta_05: float
    length_hat_1e4: float
    length_hat_1e2: float
    length_hat_05: float
    cmax_surface: float
    first_valid_theta: float
    layout: str


def _next_nonempty(handle) -> str:
    while True:
        line = handle.readline()
        if not line:
            return ""
        if line.strip():
            return line.strip()


def _read_numbers(handle, count: int, dtype) -> np.ndarray:
    chunks: List[np.ndarray] = []
    nread = 0
    while nread < count:
        line = handle.readline()
        if not line:
            raise ValueError(f"Unexpected EOF while reading {count} values")
        values = np.fromstring(line, sep=" ", dtype=dtype)
        if values.size:
            chunks.append(values)
            nread += int(values.size)
    result = np.concatenate(chunks) if len(chunks) > 1 else chunks[0]
    if result.size != count:
        raise ValueError(
            f"VTK section contains {result.size} values; expected {count}"
        )
    return result


def read_legacy_ascii_vtk(
    filename: Path,
    requested_fields: Sequence[str] = ("f", "comp"),
) -> Tuple[np.ndarray, np.ndarray, Dict[str, np.ndarray]]:
    """Read points, VTK_PIXEL connectivity and selected point scalars."""
    with filename.open("r", encoding="ascii", errors="strict") as handle:
        line = _next_nonempty(handle)
        while line and not line.startswith("POINTS "):
            line = _next_nonempty(handle)
        if not line:
            raise ValueError(f"No POINTS section in {filename}")

        point_count = int(line.split()[1])
        points = _read_numbers(handle, 3*point_count, float).reshape((-1, 3))

        line = _next_nonempty(handle)
        if not line.startswith("CELLS "):
            raise ValueError(f"Expected CELLS after POINTS in {filename}")
        _, cell_count_text, cell_size_text = line.split()[:3]
        cell_count = int(cell_count_text)
        cell_size = int(cell_size_text)
        packed_cells = _read_numbers(handle, cell_size, np.int64)

        # All present validation files use VTK_PIXEL (four vertices).
        if cell_size != 5*cell_count:
            raise ValueError(
                "Only four-node VTK_PIXEL cells are supported by this script"
            )
        packed_cells = packed_cells.reshape((cell_count, 5))
        if not np.all(packed_cells[:, 0] == 4):
            raise ValueError("A non-four-node cell was found")
        cells = packed_cells[:, 1:5].copy()

        line = _next_nonempty(handle)
        if not line.startswith("CELL_TYPES "):
            raise ValueError(f"Expected CELL_TYPES in {filename}")
        type_count = int(line.split()[1])
        cell_types = _read_numbers(handle, type_count, np.int64)
        if type_count != cell_count or not np.all(cell_types == 8):
            raise ValueError("Only VTK_PIXEL (cell type 8) is supported")

        line = _next_nonempty(handle)
        if not line.startswith("POINT_DATA "):
            raise ValueError(f"Expected POINT_DATA in {filename}")
        data_count = int(line.split()[1])
        if data_count != point_count:
            raise ValueError("POINT_DATA size differs from POINTS size")

        requested = set(requested_fields)
        fields: Dict[str, np.ndarray] = {}
        while True:
            line = _next_nonempty(handle)
            if not line:
                break
            words = line.split()
            if words[0] == "SCALARS":
                name = words[1]
                components = int(words[3]) if len(words) > 3 else 1
                lookup = _next_nonempty(handle)
                if not lookup.startswith("LOOKUP_TABLE"):
                    raise ValueError(f"Missing LOOKUP_TABLE for scalar {name}")
                values = _read_numbers(handle, data_count*components, float)
                if name in requested:
                    fields[name] = (
                        values if components == 1
                        else values.reshape((data_count, components))
                    )
            elif words[0] == "VECTORS":
                name = words[1]
                values = _read_numbers(handle, 3*data_count, float)
                if name in requested:
                    fields[name] = values.reshape((data_count, 3))
            else:
                raise ValueError(f"Unsupported VTK data section: {line}")

    missing = requested.difference(fields)
    if missing:
        raise ValueError(f"Missing requested point fields: {sorted(missing)}")
    return points, cells, fields


def coordinate_transform(
    points: np.ndarray,
    liquid_fraction: np.ndarray,
    composition: np.ndarray,
    layout: str,
) -> Tuple[np.ndarray, str]:
    """Return (z,r), with r=0 at the axis and comp=1 on z<0."""
    xy = points[:, :2]
    domain_min = np.min(xy, axis=0)
    domain_max = np.max(xy, axis=0)

    if layout == "native":
        radial_axis = 1
    elif layout == "gfs-swapped":
        radial_axis = 0
    else:
        mask = liquid_fraction > 0.5
        if np.count_nonzero(mask) < 10:
            raise ValueError("Cannot infer coordinate layout: too few liquid points")
        liquid_span = np.ptp(xy[mask], axis=0)
        radial_axis = int(np.argmin(liquid_span))

    axial_axis = 1 - radial_axis
    radial_values = xy[:, radial_axis]
    liquid = liquid_fraction > 0.5
    distance_to_min = np.min(radial_values[liquid]) - domain_min[radial_axis]
    distance_to_max = domain_max[radial_axis] - np.max(radial_values[liquid])
    if distance_to_min <= distance_to_max:
        radial = radial_values - domain_min[radial_axis]
        side = "min"
    else:
        radial = domain_max[radial_axis] - radial_values
        side = "max"

    axial = xy[:, axial_axis].copy()
    low_sigma_weights = np.clip(composition, 0.0, None)
    high_sigma_weights = np.clip(liquid_fraction - composition, 0.0, None)
    low_sigma_centroid = np.average(axial, weights=low_sigma_weights)
    high_sigma_centroid = np.average(axial, weights=high_sigma_weights)
    axial_flipped = low_sigma_centroid > high_sigma_centroid
    if axial_flipped:
        axial *= -1.0
    detected = (
        f"radial=vtk_{'xy'[radial_axis]}({side}),"
        f"axial={'-' if axial_flipped else ''}vtk_{'xy'[axial_axis]}"
    )
    return np.column_stack((axial, radial)), detected


class AdaptivePixelMesh:
    """Bilinear interpolation on an adaptive VTK_PIXEL quadtree."""

    def __init__(
        self,
        coordinates: np.ndarray,
        cells: np.ndarray,
        fields: Mapping[str, np.ndarray],
    ) -> None:
        self.coordinates = coordinates
        self.cells = cells
        self.fields = fields

        vertex_coordinates = coordinates[cells]
        self.zmin = np.min(vertex_coordinates[:, :, 0], axis=1)
        self.zmax = np.max(vertex_coordinates[:, :, 0], axis=1)
        self.rmin = np.min(vertex_coordinates[:, :, 1], axis=1)
        self.rmax = np.max(vertex_coordinates[:, :, 1], axis=1)
        self.domain_zmin = float(np.min(coordinates[:, 0]))
        self.domain_zmax = float(np.max(coordinates[:, 0]))
        self.domain_rmin = float(np.min(coordinates[:, 1]))
        self.domain_rmax = float(np.max(coordinates[:, 1]))
        self.domain_size = max(
            self.domain_zmax - self.domain_zmin,
            self.domain_rmax - self.domain_rmin,
        )

        width = np.maximum(self.zmax - self.zmin, self.rmax - self.rmin)
        levels = np.rint(np.log2(self.domain_size/width)).astype(int)
        self.min_level = int(np.min(levels))
        self.max_level = int(np.max(levels))
        self.min_cell_width = float(np.min(width))

        self.level_maps: Dict[int, Dict[Tuple[int, int], int]] = {}
        for index, level in enumerate(levels):
            cell_width = self.domain_size/(1 << int(level))
            iz = int(round((self.zmin[index] - self.domain_zmin)/cell_width))
            ir = int(round((self.rmin[index] - self.domain_rmin)/cell_width))
            self.level_maps.setdefault(int(level), {})[(iz, ir)] = index

        # Reorder each pixel into (zmin,rmin), (zmax,rmin),
        # (zmin,rmax), (zmax,rmax), independently of the VTK axis layout.
        ordered = np.empty_like(cells)
        targets = (
            (self.zmin, self.rmin),
            (self.zmax, self.rmin),
            (self.zmin, self.rmax),
            (self.zmax, self.rmax),
        )
        for corner, (ztarget, rtarget) in enumerate(targets):
            distance = (
                (vertex_coordinates[:, :, 0] - ztarget[:, None])**2
                + (vertex_coordinates[:, :, 1] - rtarget[:, None])**2
            )
            local_corner = np.argmin(distance, axis=1)
            ordered[:, corner] = cells[np.arange(cells.shape[0]), local_corner]
        self.ordered_cells = ordered

    def locate_cell(self, z: float, r: float) -> Optional[int]:
        if not (
            self.domain_zmin <= z <= self.domain_zmax
            and self.domain_rmin <= r <= self.domain_rmax
        ):
            return None
        for level in range(self.max_level, self.min_level - 1, -1):
            width = self.domain_size/(1 << level)
            iz = int(math.floor((z - self.domain_zmin)/width))
            ir = int(math.floor((r - self.domain_rmin)/width))
            upper = (1 << level) - 1
            iz = min(max(iz, 0), upper)
            ir = min(max(ir, 0), upper)
            index = self.level_maps.get(level, {}).get((iz, ir))
            if index is not None:
                return index
        return None

    def sample(self, field_name: str, z: float, r: float) -> float:
        index = self.locate_cell(z, r)
        if index is None:
            return math.nan
        dz = self.zmax[index] - self.zmin[index]
        dr = self.rmax[index] - self.rmin[index]
        if dz <= 0.0 or dr <= 0.0:
            return math.nan
        tz = min(max((z - self.zmin[index])/dz, 0.0), 1.0)
        tr = min(max((r - self.rmin[index])/dr, 0.0), 1.0)
        ids = self.ordered_cells[index]
        values = self.fields[field_name][ids]
        return float(
            (1.0 - tz)*(1.0 - tr)*values[0]
            + tz*(1.0 - tr)*values[1]
            + (1.0 - tz)*tr*values[2]
            + tz*tr*values[3]
        )


def interface_concentration_on_ray(
    mesh: AdaptivePixelMesh,
    alpha: float,
    radial_scan_max: float = 1.75,
) -> Tuple[bool, float, float, float, float]:
    """Return validity, maximum inward C, interface radius, z and r."""
    ca = math.cos(alpha)
    sa = math.sin(alpha)
    previous_radius = 0.0
    previous_f = mesh.sample("f", HIGH_SIGMA_CENTRE, 0.0)
    if not np.isfinite(previous_f) or previous_f < 0.5:
        return False, 0.0, math.nan, math.nan, math.nan

    # Find the first liquid-to-gas crossing.  Near the bridge, the union of
    # the two drops remains liquid beyond the high-sigma drop and no crossing
    # is found inside radial_scan_max; these samples are intentionally invalid.
    bracket: Optional[Tuple[float, float]] = None
    scan_step = max(4.0*mesh.min_cell_width, 0.01)
    radius = scan_step
    while radius <= radial_scan_max + 0.5*scan_step:
        z = HIGH_SIGMA_CENTRE + radius*ca
        r = radius*sa
        current_f = mesh.sample("f", z, r)
        if not np.isfinite(current_f):
            break
        if previous_f >= 0.5 and current_f < 0.5:
            bracket = (previous_radius, radius)
            break
        previous_radius = radius
        previous_f = current_f
        radius += scan_step

    if bracket is None:
        return False, 0.0, math.nan, math.nan, math.nan

    lower, upper = bracket
    for _ in range(32):
        middle = 0.5*(lower + upper)
        fmiddle = mesh.sample(
            "f",
            HIGH_SIGMA_CENTRE + middle*ca,
            middle*sa,
        )
        if not np.isfinite(fmiddle):
            return False, 0.0, math.nan, math.nan, math.nan
        if fmiddle >= 0.5:
            lower = middle
        else:
            upper = middle
    interface_radius = 0.5*(lower + upper)

    cmax = 0.0
    inward_step = 0.5*mesh.min_cell_width
    for sample_index in range(13):
        radius_in = max(interface_radius - sample_index*inward_step, 0.0)
        z = HIGH_SIGMA_CENTRE + radius_in*ca
        r = radius_in*sa
        fvalue = mesh.sample("f", z, r)
        comp = mesh.sample("comp", z, r)
        if np.isfinite(fvalue) and np.isfinite(comp) and fvalue > 1.0e-5:
            cmax = max(cmax, min(max(comp/fvalue, 0.0), 1.0))

    z_interface = HIGH_SIGMA_CENTRE + interface_radius*ca
    r_interface = interface_radius*sa
    return True, cmax, interface_radius, z_interface, r_interface


def connected_front(
    theta: np.ndarray,
    valid: np.ndarray,
    concentration: np.ndarray,
    threshold: float,
    seed_window: float,
    gap_tolerance: int,
) -> float:
    """Find the coating component connected to the unresolved bridge region."""
    valid_indices = np.flatnonzero(valid)
    if valid_indices.size == 0:
        return 0.0
    first_valid = int(valid_indices[0])
    seed_candidates = np.flatnonzero(
        valid
        & (concentration >= threshold)
        & (theta <= theta[first_valid] + seed_window)
    )
    if seed_candidates.size == 0:
        return 0.0

    seed = int(seed_candidates[0])
    last_coated = seed
    gap = 0
    for index in range(seed + 1, theta.size):
        if valid[index] and concentration[index] >= threshold:
            last_coated = index
            gap = 0
        elif valid[index]:
            gap += 1
            if gap >= gap_tolerance:
                break
        # Invalid surface rays do not end a component by themselves.
    return float(theta[last_coated])


def extract_front(
    vtk_file: Path,
    case_name: str,
    gamma_tilde: float,
    primary_threshold: float,
    ntheta: int,
    seed_window: float,
    layout: str,
) -> Tuple[FrontResult, Dict[str, np.ndarray]]:
    points, cells, fields = read_legacy_ascii_vtk(vtk_file)
    coordinates, detected_layout = coordinate_transform(
        points, fields["f"], fields["comp"], layout
    )
    mesh = AdaptivePixelMesh(coordinates, cells, fields)

    theta_available = math.pi - THETA_BRIDGE
    theta = np.linspace(0.0, theta_available, ntheta + 1)
    valid = np.zeros(theta.size, dtype=bool)
    concentration = np.zeros(theta.size)
    interface_z = np.full(theta.size, np.nan)
    interface_r = np.full(theta.size, np.nan)

    for index, theta_value in enumerate(theta):
        alpha = math.pi - (THETA_BRIDGE + float(theta_value))
        ok, cvalue, _, zvalue, rvalue = interface_concentration_on_ray(mesh, alpha)
        valid[index] = ok
        concentration[index] = cvalue
        interface_z[index] = zvalue
        interface_r[index] = rvalue

    thresholds = (1.0e-4, primary_threshold, 1.0e-2, 0.5)
    fronts = [
        connected_front(
            theta,
            valid,
            concentration,
            threshold,
            seed_window,
            gap_tolerance=4,
        )
        for threshold in thresholds
    ]

    match = TIME_RE.search(vtk_file.name)
    if not match:
        raise ValueError(f"Cannot extract t/tau1 from {vtk_file.name}")
    t_tau1 = int(match.group(1))/1000.0
    t_hat = t_tau1*gamma_tilde**2/OH1**3
    scale_l = gamma_tilde/OH1**2
    length_hat = [DROP_RADIUS*front*scale_l for front in fronts]
    first_valid = float(theta[np.flatnonzero(valid)[0]]) if np.any(valid) else math.nan

    result = FrontResult(
        case=case_name,
        gamma_tilde=gamma_tilde,
        vtk_file=str(vtk_file),
        t_tau1=t_tau1,
        t_hat=t_hat,
        theta_front=fronts[1],
        length_over_r=DROP_RADIUS*fronts[1],
        length_hat=length_hat[1],
        theta_1e4=fronts[0],
        theta_1e2=fronts[2],
        theta_05=fronts[3],
        length_hat_1e4=length_hat[0],
        length_hat_1e2=length_hat[2],
        length_hat_05=length_hat[3],
        cmax_surface=float(np.max(concentration[valid])) if np.any(valid) else 0.0,
        first_valid_theta=first_valid,
        layout=detected_layout,
    )
    diagnostic = {
        "theta": theta,
        "valid": valid,
        "concentration": concentration,
        "interface_z": interface_z,
        "interface_r": interface_r,
        "coordinates": coordinates,
        "f": fields["f"],
        "comp": fields["comp"],
    }
    return result, diagnostic


def write_results_csv(results: Sequence[FrontResult], filename: Path) -> None:
    fieldnames = list(FrontResult.__dataclass_fields__)
    with filename.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for result in results:
            writer.writerow(result.__dict__)


def fit_power_law(results: Sequence[Union[FrontResult, ScalingPoint]]) -> Tuple[float, float, float, int]:
    valid = [r for r in results if r.t_hat > 0.0 and r.length_hat > 0.0]
    if len(valid) < 3:
        return math.nan, math.nan, math.nan, len(valid)

    # Hack et al. note an initial-condition transient.  Use the later 60% of
    # the available log-time range for a compact diagnostic fit.
    log_t = np.log([r.t_hat for r in valid])
    log_l = np.log([r.length_hat for r in valid])
    cutoff = np.quantile(log_t, 0.40)
    use = log_t >= cutoff
    slope, intercept = np.polyfit(log_t[use], log_l[use], 1)
    fitted = intercept + slope*log_t[use]
    residual = log_l[use] - fitted
    total = log_l[use] - np.mean(log_l[use])
    r_squared = 1.0 - np.sum(residual**2)/np.sum(total**2) if np.sum(total**2) else math.nan
    return float(math.exp(intercept)), float(slope), float(r_squared), int(np.count_nonzero(use))


def plot_scaling(
    grouped_results: Mapping[str, Sequence[Union[FrontResult, ScalingPoint]]],
    output_png: Path,
    output_pdf: Path,
) -> None:
    # Compact Origin-like journal styling following the supplied reference:
    # square frame, inward log ticks, open symbols, no grid and no data lines.
    style = {
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "mathtext.default": "bf",
        "font.size": 14,
        "font.weight": "bold",
        "axes.labelweight": "bold",
        "axes.linewidth": 1.60,
    }
    with plt.rc_context(style):
        # Preserve the YGB font scale on an exact 25 cm square canvas.
        fig, ax = plt.subplots(figsize=(25.0/2.54, 25.0/2.54))
        ax.set_box_aspect(1.0)
        colours = {"2": "black", "5": "red"}
        markers = {"2": "s", "5": "o"}

        all_positive_t: List[float] = []
        all_positive_l: List[float] = []
        for case_name, case_results in grouped_results.items():
            positive = [
                result for result in case_results
                if result.t_hat > 0 and result.length_hat > 0
            ]
            if not positive:
                continue
            t_hat = np.array([result.t_hat for result in positive])
            l_hat = np.array([result.length_hat for result in positive])
            sigma_star = float(case_name)  # sigma2/sigma1
            colour = colours.get(case_name, "black")
            ax.loglog(
                t_hat,
                l_hat,
                linestyle="none",
                marker=markers.get(case_name, "o"),
                markersize=11.0,
                markerfacecolor="none",
                markeredgecolor=colour,
                markeredgewidth=2.0,
                color=colour,
                label=rf"$\frac{{\sigma_2}}{{\sigma_1}}={sigma_star:g}$",
            )
            all_positive_t.extend(t_hat.tolist())
            all_positive_l.extend(l_hat.tolist())

        if all_positive_t:
            xmin = 10.0**math.floor(math.log10(min(all_positive_t)))
            xmax = 10.0**math.ceil(math.log10(max(all_positive_t)))
            log_t = np.log(np.asarray(all_positive_t))
            log_l = np.log(np.asarray(all_positive_l))
            # Koldeweij et al. give the common 3/4 Marangoni-spreading
            # exponent.  Determine only the prefactor from both present cases
            # so the single reference line passes through this dataset.
            exponent = 0.75
            log_prefactor = float(np.mean(log_l - exponent*log_t))
            prefactor = float(math.exp(log_prefactor))
            t_fit = np.logspace(
                math.log10(xmin),
                math.log10(xmax),
                400,
            )
            l_fit = prefactor*t_fit**exponent
            ax.loglog(
                t_fit,
                l_fit,
                color="black",
                linestyle=":",
                linewidth=2.60,
                label="Koldeweij et al. (2019)",
            )
            ymin_data = min(all_positive_l)
            ymax_data = max(all_positive_l)
            ymin = 10.0**math.floor(math.log10(ymin_data))
            ymax = 10.0**math.ceil(math.log10(ymax_data))

            # Use the same number of logarithmic decades on both axes and
            # centre the fixed scaling law at the geometrical centre of the
            # plotting window.  This changes only the displayed y limits; the
            # data and the fitted 3/4 scaling law remain unchanged.
            x_decades = math.log10(xmax/xmin)
            y_decades = math.log10(ymax/ymin)
            common_decades = max(x_decades, y_decades)
            xmax = xmin*10.0**common_decades
            x_centre = math.sqrt(xmin*xmax)
            y_centre = prefactor*x_centre**exponent
            half_span = 10.0**(0.5*common_decades)
            ymin = y_centre/half_span
            ymax = y_centre*half_span
            ax.set_xlim(xmin, xmax)
            ax.set_ylim(ymin, ymax)

        ax.set_xlabel(
            r"$t\,/\,[\mu^3/(\rho_{\ell}\,\Delta\sigma^2)]$",
            fontsize=30,
            fontweight="bold",
            labelpad=8,
        )
        ax.set_ylabel(
            r"$L(t)\,/\,[\mu^2/(\rho_{\ell}\,\Delta\sigma)]$",
            fontsize=30,
            fontweight="bold",
            labelpad=10,
        )
        ax.grid(False)
        ax.tick_params(
            axis="both",
            which="major",
            direction="in",
            length=8.0,
            width=1.50,
            top=False,
            right=False,
            labelsize=24,
        )
        ax.tick_params(
            axis="both",
            which="minor",
            direction="in",
            length=4.8,
            width=1.25,
            top=False,
            right=False,
        )
        for spine in ax.spines.values():
            spine.set_linewidth(1.60)
            spine.set_color("black")
        for tick_label in ax.get_xticklabels() + ax.get_yticklabels():
            tick_label.set_fontweight("bold")
        legend_handles, legend_labels = ax.get_legend_handles_labels()
        legend_order = [2, 0, 1]
        legend = ax.legend(
            [legend_handles[index] for index in legend_order],
            [legend_labels[index] for index in legend_order],
            loc="upper left",
            frameon=False,
            handlelength=2.15,
            handletextpad=0.50,
            borderaxespad=0.35,
            markerscale=1.15,
            labelspacing=0.55,
            prop={"family": "serif", "weight": "bold", "size": 14},
        )
        legend_texts = legend.get_texts()
        if legend_texts:
            legend_texts[0].set_fontsize(8)
            legend_texts[0].set_fontweight("normal")
        fig.subplots_adjust(left=0.16, right=0.98, bottom=0.14, top=0.98)
        fig.savefig(output_png, dpi=600, bbox_inches="tight")
        fig.savefig(output_pdf, bbox_inches="tight")
        plt.close(fig)


def plot_front_checks(
    diagnostics: Mapping[str, Tuple[FrontResult, Mapping[str, np.ndarray]]],
    output_png: Path,
) -> None:
    if not diagnostics:
        return
    fig, axes = plt.subplots(
        1,
        len(diagnostics),
        figsize=(6.2*len(diagnostics), 4.5),
        constrained_layout=True,
        squeeze=False,
    )

    for axis, (case_name, (result, diagnostic)) in zip(axes[0], diagnostics.items()):
        coordinates = diagnostic["coordinates"]
        fvalue = diagnostic["f"]
        comp = diagnostic["comp"]
        concentration = np.divide(
            comp,
            fvalue,
            out=np.zeros_like(comp),
            where=fvalue > 1.0e-5,
        )
        interface_points = (fvalue > 0.05) & (fvalue < 0.95)
        if np.count_nonzero(interface_points) > 30000:
            indices = np.flatnonzero(interface_points)[::
                int(math.ceil(np.count_nonzero(interface_points)/30000))
            ]
        else:
            indices = np.flatnonzero(interface_points)
        scatter = axis.scatter(
            coordinates[indices, 0],
            coordinates[indices, 1],
            c=np.clip(concentration[indices], 0.0, 1.0),
            cmap="coolwarm",
            vmin=0.0,
            vmax=1.0,
            s=2.0,
            linewidths=0,
        )

        theta = diagnostic["theta"]
        valid = diagnostic["valid"]
        zline = diagnostic["interface_z"]
        rline = diagnostic["interface_r"]
        axis.plot(zline[valid], rline[valid], color="0.15", linewidth=0.6)

        # Hack's L is an angular length on the INITIAL high-sigma drop.  The
        # coloured free surface above is the current, deformed interface.
        beta_initial = np.linspace(THETA_BRIDGE, math.pi, 500)
        initial_z = HIGH_SIGMA_CENTRE - np.cos(beta_initial)
        initial_r = np.sin(beta_initial)
        axis.plot(
            initial_z,
            initial_r,
            color="0.35",
            linestyle="--",
            linewidth=1.0,
            label="initial high-$\\gamma$ surface",
        )
        start_z = HIGH_SIGMA_CENTRE - math.cos(THETA_BRIDGE)
        start_r = math.sin(THETA_BRIDGE)
        axis.plot(
            start_z,
            start_r,
            marker="D",
            markersize=6.5,
            markerfacecolor="white",
            markeredgecolor="black",
            zorder=8,
        )
        axis.annotate(
            "start: initial bridge edge",
            xy=(start_z, start_r),
            xytext=(0.12, 0.17),
            textcoords="data",
            fontsize=8.5,
            arrowprops=dict(arrowstyle="->", color="0.15", linewidth=0.9),
        )
        axis.plot(
            HIGH_SIGMA_CENTRE,
            0.0,
            marker="+",
            markersize=8,
            markeredgewidth=1.2,
            color="0.15",
        )
        if result.theta_front > 0.0:
            index = int(np.nanargmin(np.abs(theta - result.theta_front)))
            beta_arc = np.linspace(
                THETA_BRIDGE,
                THETA_BRIDGE + result.theta_front,
                180,
            )
            arc_z = HIGH_SIGMA_CENTRE - np.cos(beta_arc)
            arc_r = np.sin(beta_arc)
            axis.plot(
                arc_z,
                arc_r,
                color="#762a83",
                linewidth=3.0,
                label=r"measured $L/R=\theta_{\rm front}$",
                zorder=7,
            )
            if arc_z.size > 8:
                axis.annotate(
                    "",
                    xy=(arc_z[-1], arc_r[-1]),
                    xytext=(arc_z[-8], arc_r[-8]),
                    arrowprops=dict(
                        arrowstyle="-|>",
                        color="#762a83",
                        linewidth=2.0,
                    ),
                    zorder=8,
                )
            axis.plot(
                [HIGH_SIGMA_CENTRE, zline[index]],
                [0.0, rline[index]],
                color="#762a83",
                linestyle=":",
                linewidth=1.0,
            )
            axis.plot(
                zline[index],
                rline[index],
                marker="*",
                markersize=12,
                markerfacecolor="#ffd92f",
                markeredgecolor="black",
                label="detected front",
            )
            axis.legend(frameon=False, loc="upper right", fontsize=8.0)

        axis.set_aspect("equal", adjustable="box")
        axis.set_xlim(-2.25, 2.25)
        axis.set_ylim(0.0, 1.8)
        axis.set_xlabel(r"$z/R$")
        axis.set_ylabel(r"$r/R$")
        axis.set_title(
            rf"$\widetilde{{\gamma}}={result.gamma_tilde:g}$, "
            rf"$t/\tau_1={result.t_tau1:.3f}$"
        )
    colourbar = fig.colorbar(scatter, ax=axes.ravel().tolist(), shrink=0.82)
    colourbar.set_label(r"Low-$\gamma$ liquid fraction $C$")
    fig.savefig(output_png, dpi=300)
    plt.close(fig)


def plot_length_definition(output_png: Path, theta_example: float = 0.9) -> None:
    """Draw the initial-sphere angular definition used in Hack Fig. 12."""
    fig, axis = plt.subplots(figsize=(8.0, 4.5), constrained_layout=True)

    angle = np.linspace(0.0, math.pi, 500)
    left_z = -HIGH_SIGMA_CENTRE + np.cos(angle)
    left_r = np.sin(angle)
    right_z = HIGH_SIGMA_CENTRE - np.cos(angle)
    right_r = np.sin(angle)
    axis.fill_between(left_z, 0.0, left_r, color="#d73027", alpha=0.20)
    axis.fill_between(right_z, 0.0, right_r, color="#4575b4", alpha=0.18)
    axis.plot(left_z, left_r, color="#d73027", linewidth=2.0)
    axis.plot(right_z, right_r, color="#4575b4", linewidth=2.0)

    start_z = HIGH_SIGMA_CENTRE - math.cos(THETA_BRIDGE)
    start_r = math.sin(THETA_BRIDGE)
    beta_front = THETA_BRIDGE + theta_example
    front_z = HIGH_SIGMA_CENTRE - math.cos(beta_front)
    front_r = math.sin(beta_front)
    beta_arc = np.linspace(THETA_BRIDGE, beta_front, 200)
    arc_z = HIGH_SIGMA_CENTRE - np.cos(beta_arc)
    arc_r = np.sin(beta_arc)

    axis.plot(
        arc_z,
        arc_r,
        color="#762a83",
        linewidth=5.0,
        solid_capstyle="round",
        zorder=6,
    )
    axis.annotate(
        "",
        xy=(arc_z[-1], arc_r[-1]),
        xytext=(arc_z[-12], arc_r[-12]),
        arrowprops=dict(arrowstyle="-|>", color="#762a83", linewidth=2.5),
        zorder=7,
    )
    axis.plot(
        [HIGH_SIGMA_CENTRE, front_z],
        [0.0, front_r],
        color="#762a83",
        linestyle="--",
        linewidth=1.3,
    )
    axis.plot(
        [HIGH_SIGMA_CENTRE, start_z],
        [0.0, start_r],
        color="0.25",
        linestyle="--",
        linewidth=1.0,
    )
    axis.plot(
        HIGH_SIGMA_CENTRE,
        0.0,
        marker="+",
        markersize=11,
        markeredgewidth=1.6,
        color="black",
        zorder=8,
    )
    axis.plot(
        start_z,
        start_r,
        marker="D",
        markersize=8,
        markerfacecolor="white",
        markeredgecolor="black",
        zorder=8,
    )
    axis.plot(
        front_z,
        front_r,
        marker="*",
        markersize=15,
        markerfacecolor="#ffd92f",
        markeredgecolor="black",
        zorder=8,
    )

    axis.annotate(
        "start point\n(initial bridge edge)",
        xy=(start_z, start_r),
        xytext=(-0.35, 0.32),
        ha="right",
        fontsize=10,
        arrowprops=dict(arrowstyle="->", linewidth=1.0),
    )
    axis.annotate(
        "surface-tension front",
        xy=(front_z, front_r),
        xytext=(1.35, 1.28),
        ha="center",
        fontsize=10,
        arrowprops=dict(arrowstyle="->", linewidth=1.0),
    )
    axis.text(
        0.43,
        1.16,
        r"$L=R\,\theta_{\mathrm{front}}$",
        color="#762a83",
        fontsize=15,
        weight="bold",
    )
    axis.text(-1.03, 0.55, r"low-$\gamma$ drop, $C=1$", ha="center", fontsize=11)
    axis.text(1.02, 0.48, r"initial high-$\gamma$ drop, $C=0$", ha="center", fontsize=11)
    axis.text(
        HIGH_SIGMA_CENTRE + 0.04,
        0.06,
        "initial high-$\\gamma$ centre",
        fontsize=9.5,
    )

    axis.set_aspect("equal", adjustable="box")
    axis.set_xlim(-2.25, 2.25)
    axis.set_ylim(-0.02, 1.55)
    axis.set_xlabel(r"axial coordinate $z/R$")
    axis.set_ylabel(r"radial coordinate $r/R$")
    axis.set_title("Length used in the Hack et al. spreading scaling")
    axis.spines[["top", "right"]].set_visible(False)
    fig.savefig(output_png, dpi=300)
    plt.close(fig)


def discover_vtk(case_directory: Path) -> List[Path]:
    return sorted(
        case_directory.glob("fields-hack12-tau1-*.vtk"),
        key=lambda path: int(TIME_RE.search(path.name).group(1))
        if TIME_RE.search(path.name) else -1,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "root",
        nargs="?",
        type=Path,
        default=PROJECT / "VTK",
        help="directory containing 2/ and 5/ (default: VTK/)",
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=1.0e-3,
        help="primary surface concentration threshold (default: 1e-3)",
    )
    parser.add_argument(
        "--ntheta",
        type=int,
        default=720,
        help="number of angular intervals on the high-sigma drop",
    )
    parser.add_argument(
        "--seed-window",
        type=float,
        default=0.30,
        help="maximum angular gap after the first valid ray used to seed coating",
    )
    parser.add_argument(
        "--layout",
        choices=("auto", "native", "gfs-swapped"),
        default="auto",
        help="VTK coordinate layout (default: infer from liquid footprint)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=PROJECT / "data",
        help="destination for the CSV files (default: data/)",
    )
    parser.add_argument(
        "--figure-dir",
        type=Path,
        default=PROJECT / "figure",
        help="destination for the front diagrams (default: figure/)",
    )
    args = parser.parse_args()

    root = args.root.resolve()
    output_dir = args.output_dir.resolve()
    figure_dir = args.figure_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    figure_dir.mkdir(parents=True, exist_ok=True)

    all_results: List[FrontResult] = []
    grouped: Dict[str, List[FrontResult]] = {}
    last_diagnostics: Dict[str, Tuple[FrontResult, Mapping[str, np.ndarray]]] = {}

    for case_name, gamma_tilde in CASE_GAMMA_TILDE.items():
        vtk_files = discover_vtk(root/case_name)
        if not vtk_files:
            raise SystemExit(f"No VTK snapshots found in {root / case_name}")
        grouped[case_name] = []
        for vtk_index, vtk_file in enumerate(vtk_files):
            print(f"reading {vtk_file}")
            result, diagnostic = extract_front(
                vtk_file,
                case_name,
                gamma_tilde,
                args.threshold,
                args.ntheta,
                args.seed_window,
                args.layout,
            )
            # Keep the CSV portable when the project is moved to another machine.
            result.vtk_file = vtk_file.relative_to(root.parent).as_posix()
            grouped[case_name].append(result)
            all_results.append(result)
            print(
                f"  t/tau1={result.t_tau1:.3f}, t*={result.t_hat:.6g}, "
                f"theta={result.theta_front:.6g}, L*={result.length_hat:.6g}, "
                f"Cmax={result.cmax_surface:.6g}, layout={result.layout}"
            )
            if vtk_index == len(vtk_files) - 1:
                last_diagnostics[case_name] = (result, diagnostic)
            else:
                del diagnostic
            gc.collect()

    csv_file = output_dir / "fronts_portable.csv"
    write_results_csv(all_results, csv_file)
    for case, results in grouped.items():
        with coordinate_csv(output_dir, case).open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(ScalingPoint._fields)
            writer.writerows((row.t_hat, row.length_hat) for row in results)

    plot_front_checks(last_diagnostics, figure_dir / "hack_fig12_front_check.png")
    plot_length_definition(figure_dir / "hack_fig12_length_definition.png")

    print(f"wrote {csv_file}")
    for case_name, case_results in grouped.items():
        prefactor, exponent, r_squared, used = fit_power_law(case_results)
        if np.isfinite(exponent):
            print(
                f"fit {case_name}: L*={prefactor:.6g} t*^{exponent:.6f}, "
                f"R2={r_squared:.6f}, n={used}"
            )
        else:
            print(f"fit {case_name}: insufficient positive front data")


if __name__ == "__main__":
    main()
