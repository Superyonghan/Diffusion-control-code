#!/usr/bin/env python3
"""Plot the archived CH4/air profiles, or use --rerun for fresh Basilisk results."""

from argparse import ArgumentParser
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RED, BLUE, GREEN = "#cc392e", "#2357ad", "#15815a"
TIMES = (0.1, 0.25, 0.5, 1, 2, 4, 6, 8, 10, 12, 15, 20)
plt.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 14,
    "axes.labelsize": 17, "axes.linewidth": 1.2, "legend.frameon": False,
    "xtick.direction": "in", "ytick.direction": "in", "pdf.fonttype": 42,
    "lines.linewidth": 1.6, "lines.markersize": 6, "lines.markeredgewidth": 1.2,
})


def save(fig, folder, name):
    for ext in ("png", "pdf"):
        fig.savefig(folder / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {name}.png and .pdf in {folder}")


def panels(labels):
    fig, axes = plt.subplots(1, len(labels), figsize=(4.6 * len(labels), 4.1), layout="constrained")
    for ax, letter, label in zip(axes, "abc", labels):
        ax.set(xlabel=r"$\eta$", ylabel=label, xlim=(-4, 4), xticks=[-4, -2, 0, 2, 4])
        ax.set_ylim((200, 2700) if ax is axes[-1] else (-0.04, 1.05))
        ax.set_title(f"({letter})", loc="left", fontweight="bold")
        ax.tick_params(top=True, right=True)
    return fig, axes


def profiles(data, out):
    a = np.genfromtxt(data / "centerline.dat", names=True)
    a = a[np.abs(a["eta"]) <= 4]
    sample = np.linspace(0, len(a) - 1, 29, dtype=int)[1:-1]
    fig, (z, species, temp) = panels([r"$Z$", r"$Y_i$", r"$T$ (K)"])
    for ax, field, unit in [(z, "Z", ""), (temp, "T", "_K")]:
        ax.plot(a["eta"], a[f"{field}_exact{unit}"], "k--", label="Analytical")
        ax.plot(a["eta"][sample], a[f"{field}_num{unit}"][sample], "o",
                color=RED, mfc="white", label="Numerical")
        ax.legend(loc="upper right" if ax is z else "upper left", fontsize=12)
    for field, label, color, marker, offset in [
        ("YF", "Fuel", RED, "o", 0.53), ("YO", "Oxidizer", BLUE, "s", 0.85),
        ("YP", "Product", GREEN, "^", 0.21),
    ]:
        # Separate markers where two species have zero mass fraction.
        sample = ((np.arange(16) + offset) * len(a) / 16).astype(int)
        species.plot(a["eta"], a[field + "_exact"], "--", color=color)
        species.plot(a["eta"][sample], a[field + "_num"][sample], marker,
                     color=color, mfc="white", ms=4.5, label=label)
    species.legend(loc="upper right", fontsize=12)
    save(fig, out, "user_h_profiles")


def similarity(data, out, tables):
    fig, axes = panels([r"$Z$", r"$T$ (K)"])
    errors = []
    for i, time in enumerate(TIMES):
        path = data / "time_profiles" / f"centerline_t{round(time * 1000):05d}ms.dat"
        a = np.genfromtxt(path, names=True)
        eta = a["eta"]
        deta = np.diff(eta).mean()
        row = [time, eta.min(), eta.max()]
        a = a[np.abs(eta) <= 4]
        # Stagger symbols across times without changing any sample coordinates.
        sample = ((np.arange(6) + (i + 0.5) / len(TIMES)) * len(a) / 6).astype(int)
        for ax, num, exact in zip(axes, ("Z_num", "T_num_K"), ("Z_exact", "T_exact_K")):
            ax.plot(a["eta"][sample], a[num][sample], "os^D"[i // 3],
                    color=(RED, BLUE, GREEN)[i % 3], mfc="white", ms=3.3, mew=0.8, label=f"{time:g} s")
            e = np.abs(a[num] - a[exact])
            row.extend([e.sum() * deta, np.sqrt((e**2).sum() * deta), e.max()])
        errors.append(row)
    # The exact similarity profiles are time independent. Use the finest eta sampling at 20 s.
    handles, labels = axes[0].get_legend_handles_labels()
    for ax, exact in zip(axes, ("Z_exact", "T_exact_K")):
        line, = ax.plot(a["eta"], a[exact], "k--", zorder=1, label="Analytical")
        ax.legend(handles=[line], loc="upper right" if ax is axes[0] else "upper left", fontsize=12)
    fig.legend(handles, labels, loc="outside lower center", ncols=6, fontsize=12, markerscale=1.5)
    save(fig, out, "user_h_similarity_collapse_0p1_20s")
    if tables:
        np.savetxt(tables / "similarity_time_errors.dat", errors, fmt="%.10e",
                   header="t eta_min eta_max L1eta_Z L2eta_Z Linf_Z L1eta_T L2eta_T Linf_T")


def convergence(results, out):
    paths = [results / f"user_h_ch4_air_N{n:04d}/summary.dat" for n in (128, 256, 512)]
    if not all(path.is_file() for path in paths):
        print("Skipping convergence plot. It requires all three grid summaries.")
        return
    fields = ("Nx", "Ny", "dx", "L1_Z", "L1_T", "J_rel", "reacted_rel")
    d = np.concatenate([np.genfromtxt(p, names=True, usecols=fields, ndmin=1) for p in paths])
    table = np.column_stack([d["Nx"], d["Ny"], d["dx"], d["L1_Z"], d["L1_T"],
                             abs(d["J_rel"]), abs(d["reacted_rel"])])
    np.savetxt(results / "convergence_table.dat", table,
               header="Nx Ny dx L1_Z L1_T abs_J_rel abs_reacted_rel")
    fig, ax = plt.subplots(figsize=(5.5, 4.3), layout="constrained")
    ax.semilogy(d["Nx"], d["L1_Z"], "o-", color=RED, label=r"$L_1(Z)$")
    ax.semilogy(d["Nx"], d["L1_T"] / 1000, "s-", color=BLUE, label=r"$L_1(T)/1000$")
    ax.semilogy(d["Nx"], abs(d["reacted_rel"]), "^-", color=GREEN, label="Cumulative fuel")
    ax.set(xlabel=r"$N_x$", ylabel="Error", xticks=d["Nx"])
    ax.legend(fontsize=12)
    save(fig, out, "user_h_convergence")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rerun", action="store_true", help="Plot new output under data/results/")
    rerun = parser.parse_args().rerun
    results = ROOT / "data" / "results"
    data = results / "user_h_ch4_air_N0512" if rerun else ROOT / "data"
    out = ROOT / "figure" / "rerun" if rerun else ROOT / "figure"
    out.mkdir(parents=True, exist_ok=True)
    profiles(data, out)
    similarity(data, out, results if rerun else None)
    if rerun:
        convergence(results, out)
