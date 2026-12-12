#!/usr/bin/env python3
"""Plot the Level-9/10/11 mixing-index histories in the paper style."""

from __future__ import annotations

from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# Use the same publication formatter as the final manuscript version.  In
# particular, it maps the internal case names to the physical resolutions
# r/Delta x_min = 64, 128 and 256 and exports both PNG and vector PDF.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from publication_style import install

install()


ROOT = Path(__file__).resolve().parents[1]
FIGSIZE = (25.0 / 2.54, 20.0 / 2.54)  # exact 25 cm x 20 cm

CASE_FILES = {
    "Level 9": ROOT / "data/logs/Level9/mixing_scalar_dissipation.tsv",
    "Level 10": ROOT / "data/logs/Level10/mixing_scalar_dissipation.tsv",
    "Level 11": ROOT / "data/logs/Level11/mixing_scalar_dissipation.tsv",
}


def load_m1(path: Path) -> tuple[np.ndarray, np.ndarray]:
    if not path.is_file():
        raise FileNotFoundError(path)

    lines = path.read_text(encoding="utf-8").splitlines()
    header = next(
        line[2:].split() for line in lines if line.startswith("# t dt ")
    )
    values = np.loadtxt(path, comments="#")
    if values.ndim == 1:
        values = values[np.newaxis, :]

    columns = {name: values[:, i] for i, name in enumerate(header)}
    return columns["t"], columns["mixing_index_L1"]


def set_origin_style() -> None:
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "STIXGeneral",
                       "DejaVu Serif"],
        "font.weight": "normal",
        "mathtext.fontset": "stix",
        "axes.labelweight": "normal",
        "axes.linewidth": 1.6,
        "axes.grid": False,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": False,
        "ytick.right": False,
        "xtick.major.width": 1.6,
        "ytick.major.width": 1.6,
        "xtick.minor.width": 1.2,
        "ytick.minor.width": 1.2,
        "xtick.major.size": 7.0,
        "ytick.major.size": 7.0,
        "xtick.minor.size": 4.0,
        "ytick.minor.size": 4.0,
        "legend.frameon": False,
        "savefig.facecolor": "white",
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.06,
    })


def finish_axes(ax: plt.Axes) -> None:
    for spine in ax.spines.values():
        spine.set_color("black")
        spine.set_linewidth(1.6)
    ax.tick_params(which="both", colors="black", labelsize=24,
                   top=False, right=False)


def main() -> None:
    set_origin_style()
    fig, ax = plt.subplots(figsize=FIGSIZE)

    styles = {
        "Level 9": ("#009E73", "^"),
        "Level 10": ("#0072B2", "o"),
        "Level 11": ("#D55E00", "s"),
    }
    for label, path in CASE_FILES.items():
        time, m1 = load_m1(path)
        color, marker = styles[label]
        ax.plot(
            time,
            m1,
            color=color,
            linewidth=2.2,
            marker=marker,
            markevery=30,
            markersize=8.0,
            markerfacecolor="white",
            markeredgecolor=color,
            markeredgewidth=1.7,
            label=label,
        )

    ax.set_xlim(0.0, 12.0)
    ax.set_ylim(0.0, 0.16)
    ax.set_xlabel(r"$t^*$", fontsize=30, labelpad=8)
    ax.set_ylabel(r"$M_s$", fontsize=30, labelpad=10)
    ax.minorticks_on()
    finish_axes(ax)
    ax.legend(loc="upper left", handlelength=2.6, markerscale=1.0,
              labelspacing=0.55,
              prop={"family": "serif", "weight": "bold", "size": 28})
    fig.subplots_adjust(left=0.17, right=0.98, bottom=0.15, top=0.98)

    output = (
        ROOT / "figures/quantitative/"
        "Fig2b_Ms_L9_L10_L11_origin.png"
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=600)
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    main()
