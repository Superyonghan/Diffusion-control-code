#!/usr/bin/env python3
"""Plot mixing and cumulative heat. Use --from-logs to rebuild the section CSV."""

from argparse import ArgumentParser
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CSV = DATA / "MsZ_Qr.csv"
FIGURE = ROOT / "figure"
MS_MAX, QR_MAX, QR_STEP = 0.06, 0.03, 0.01

# Directory ID: (nominal manuscript label, colour, marker, line style).
CASES = {0: ("0", "#111111", "o", "-"),
         300: ("0.5", "#E68613", "D", (0, (1.2, 2.0))),
         900: ("1.5", "#D62728", "s", "--")}
# rho * initial volume of both equal droplets * qF, in joules.
Q_REF = 1500.0 * (2 * np.pi / 6 * (1.45e-3)**3) * 5e5


def rebuild_csv():
    ms, heat = {}, {}
    time = None
    for case in CASES:
        path = DATA / f"MaT{case}" / "logs" / "chemistry_conservation.dat"
        with path.open() as file:
            names = next(s for s in file if s.startswith("# columns:")).split()[2:]
        rows = np.loadtxt(path, ndmin=2)
        if rows.shape[1] != len(names):
            raise ValueError(f"Column mismatch in {path}")
        rows = rows[rows[:, names.index("t_star")] <= 15 + 1e-9]
        t, mf, mo, mp, q = (rows[:, names.index(k)] for k in ("t_star", "MF", "MO", "MP", "Q_release_J"))
        if time is None:
            time = t
        if len(t) != len(time) or not np.allclose(t, time, rtol=0, atol=2e-10):
            raise ValueError(f"Different output times in {path}")
        if not len(t) or not np.isfinite([t, mf, mo, mp, q]).all() or np.any(mf + mo + mp <= 0):
            raise ValueError(f"Invalid inventory or time in {path}")
        if np.any(np.diff(t) < 0) or np.any(np.diff(q) < -1e-8 * max(1., q.max())):
            raise ValueError(f"Non-monotone time or cumulative heat in {path}")
        # For s=1 and infinite-rate chemistry, YP = 1 - 2*abs(Z - 0.5).
        ms[f"MsZ_MaT{case}"] = mp / (mf + mo + mp)
        heat[f"Qr_mJ_MaT{case}"] = 1000 * q
    table = {"t_star": time, **ms, **heat}
    np.savetxt(CSV, np.column_stack(list(table.values())), delimiter=",",
               header=",".join(table), comments="", fmt="%.12g")


def plot(data, name, prefix, label, ymax, factor=1.):
    fig = plt.figure(figsize=(8, 6.4))
    ax = fig.add_axes((0.19, 0.18, 0.76, 0.76))
    for case, (ma, color, marker, style) in CASES.items():
        y = data[f"{prefix}_MaT{case}"] * factor
        ax.plot(data["t_star"], y, label=rf"$Ma_T={ma}$", color=color,
                linestyle=style, lw=3.2, marker=marker, markevery=max(1, len(y) // 15),
                ms=9, mfc="white", mec=color, mew=1.9)
    ax.set(xlim=(0, 15), xticks=np.arange(0, 16, 3), ylim=(0, ymax))
    if name == "Qr":
        ax.set_yticks(np.arange(0, ymax + 1e-6, QR_STEP))
    ax.set_xlabel(r"$t^*$", fontsize=30)
    ax.set_ylabel(label, fontsize=30)
    ax.minorticks_on()
    ax.tick_params(which="major", direction="in", width=1.6, length=8, labelsize=24)
    ax.tick_params(which="minor", direction="in", width=1.2, length=4.5)
    ax.legend(loc="upper left", frameon=False, fontsize=27, handlelength=2.4,
              handletextpad=0.55, labelspacing=0.35, borderaxespad=0.35)
    output = FIGURE / f"{name}.png"
    fig.savefig(output, dpi=600, facecolor="white")
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--from-logs", action="store_true", help="Refresh data/MsZ_Qr.csv first")
    if parser.parse_args().from_logs:
        rebuild_csv()
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "stix", "axes.linewidth": 2.0,
                         "font.serif": ["Times New Roman", "Times", "STIXGeneral", "DejaVu Serif"]})
    values = np.genfromtxt(CSV, delimiter=",", names=True, ndmin=1)
    FIGURE.mkdir(parents=True, exist_ok=True)
    plot(values, "Ms", "MsZ", r"$M_s$", MS_MAX)
    plot(values, "Qr", "Qr_mJ", r"$Q_r^*$", QR_MAX, 1e-3 / Q_REF)
