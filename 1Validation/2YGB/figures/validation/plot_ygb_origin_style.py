#!/usr/bin/env python3
"""Plot the four YGB validation cases from their progress CSVs.

Time is converted from migration units to capillary units: t* = (t/t0)/sqrt(Re*Ca).
Speeds are magnitudes. Terminal speed is the average over 2.5 <= t/t0 <= 3.
Both 600-dpi PNGs are saved next to this script.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


OUTPUT_DIR = Path(__file__).resolve().parent
DATA = OUTPUT_DIR.parents[1]  # 2YGB/ contains the four alpha_* case folders.
RE = 0.066
CA = 0.6
CAPILLARY_TIME_CONVERSION = 1.0 / np.sqrt(RE * CA)
FIGSIZE = (25.0 / 2.54, 20.0 / 2.54)  # exact 25 cm x 20 cm

# alpha_l/alpha_g: progress CSV.  The alpha=100 Level-11 result is
# intentionally excluded; the Level-10 sharpFluxTI result is used.
CASE_FILES = {
    0.1: DATA / "alpha_0p1/ygb_progress.csv",
    1.0: DATA / "alpha_1/ygb_progress.csv",
    10.0: DATA / "alpha_10/ygb_progress.csv",
    100.0: DATA / "alpha_100/ygb_progress.csv",
}


def read_metadata(line: str, key: str) -> float:
    match = re.search(rf"(?:^|\s){re.escape(key)}=([^\s]+)", line)
    if not match:
        raise ValueError(f"Missing {key!r} in CSV metadata")
    return float(match.group(1))


def load_case(alpha: float, path: Path) -> dict:
    with path.open(encoding="utf-8", newline="") as stream:
        metadata = stream.readline()
        rows = list(csv.DictReader(line for line in stream if not line.startswith("#")))
    time = np.array([float(row["t_over_t0"]) for row in rows])
    speed = np.abs([float(row["u_drop_volume_mean"]) for row in rows])
    u0 = abs(read_metadata(metadata, "U0"))
    uygb = abs(read_metadata(metadata, "UYGB"))
    terminal = ((time >= 2.5 - 1.e-10) & (time <= 3.0 + 1.e-10))
    if not np.any(terminal):
        raise ValueError(f"No terminal samples in {path}")

    return {
        "alpha": alpha,
        "time_star": time * CAPILLARY_TIME_CONVERSION,
        "speed_over_uygb": speed / uygb,
        "terminal_speed_over_u0": float(np.mean(speed[terminal]) / u0),
    }


def ygb_theory(alpha):
    """YGB prediction for mu_d/mu_o = 1: |U_YGB|/U0."""
    return 2.0 / (5.0 * (2.0 + np.asarray(alpha)))


def set_origin_style() -> None:
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "STIXGeneral", "DejaVu Serif"],
        "font.weight": "normal", "mathtext.fontset": "stix",
        "axes.labelweight": "normal", "axes.grid": False,
        "axes.edgecolor": "black", "axes.linewidth": 1.6,
        "legend.frameon": False, "savefig.facecolor": "white",
        "savefig.bbox": "tight", "savefig.pad_inches": 0.06,
    })


def save_plot(ax: plt.Axes, filename: str, legend_location: str) -> Path:
    ax.minorticks_on()
    ax.tick_params(which="both", direction="in", colors="black", labelsize=28,
                   top=False, right=False)
    ax.tick_params(which="major", width=1.6, length=7)
    ax.tick_params(which="minor", width=1.2, length=4)
    ax.legend(loc=legend_location, handlelength=2.6, markerscale=1.0, labelspacing=0.55,
              prop={"family": "serif", "weight": "bold", "size": 34})
    fig = ax.figure
    fig.subplots_adjust(left=0.16, right=0.98, bottom=0.15, top=0.98)
    output = OUTPUT_DIR / filename
    fig.savefig(output, dpi=600)
    plt.close(fig)
    return output


def plot_velocity_time(cases: list[dict]) -> Path:
    colors = ["#0072B2", "#009E73", "#E69F00", "#D55E00"]
    markers = ["o", "s", "^", "D"]

    _, ax = plt.subplots(figsize=FIGSIZE)
    ax.axhline(1.0, color="black", linestyle=":", linewidth=2.2,
               label="Saini et al. (2025)", zorder=1)

    for case, color, marker in zip(cases, colors, markers):
        ax.plot(
            case["time_star"], case["speed_over_uygb"],
            color=color, linewidth=2.5,
            marker=marker, markevery=4, markersize=13.0,
            markerfacecolor="white", markeredgecolor=color,
            markeredgewidth=2.3, gid="ygb-large-marker",
            label=rf"$\alpha_l/\alpha_g={case['alpha']:g}$",
            zorder=2,
        )

    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 1.10)
    ax.set_xlabel(r"$t^*$", fontsize=34, labelpad=8)
    ax.set_ylabel(r"$|U_l|/U_{\mathrm{YGB}}$", fontsize=34, labelpad=10)
    return save_plot(ax, "YGB_velocity_time_origin.png", "lower right")


def plot_terminal_theory(cases: list[dict]) -> Path:
    alpha_curve = np.logspace(-2, 3, 800)
    alpha_num = np.asarray([case["alpha"] for case in cases])
    speed_num = np.asarray([case["terminal_speed_over_u0"] for case in cases])

    _, ax = plt.subplots(figsize=FIGSIZE)
    ax.loglog(alpha_curve, ygb_theory(alpha_curve), color="black",
              linestyle=":", linewidth=2.5, label="Saini et al. (2025)", zorder=1)
    ax.loglog(alpha_num, speed_num, linestyle="none", marker="o",
              markersize=16.0, markerfacecolor="white",
              markeredgecolor="red", markeredgewidth=2.6,
              gid="ygb-large-marker",
              label="Present simulation", zorder=2)

    ax.set_xlim(5.e-2, 2.e2)
    ax.set_ylim(2.e-3, 3.e-1)
    ax.set_xlabel(r"$\alpha_l/\alpha_g$", fontsize=34, labelpad=8)
    ax.set_ylabel(r"$|U_l|/U_0$", fontsize=34, labelpad=10)
    return save_plot(ax, "YGB_terminal_vs_theory_origin.png", "lower left")


def main() -> None:
    set_origin_style()
    cases = [load_case(alpha, CASE_FILES[alpha]) for alpha in sorted(CASE_FILES)]
    for output in (plot_velocity_time(cases), plot_terminal_theory(cases)):
        print(output)


if __name__ == "__main__":
    main()
