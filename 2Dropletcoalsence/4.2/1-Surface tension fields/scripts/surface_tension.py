"""Rebuild the nine surface profiles and figures. Use --plot-only to reuse CSVs."""
from argparse import ArgumentParser
from pathlib import Path
import hashlib
import json
import re

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA, FIG = ROOT / "data", ROOT / "figure"
TIMES = (3, 6, 9)
# Archive ID -> manuscript label, colour and line style.
CASES = {0: ("0", "#111111", "-"), 300: ("0.5", "#E68613", (0, (1.2, 2.0))),
         900: ("1.5", "#D62728", "--")}


def interface(path):
    """Return the longest connected f=0.5 meridian, from the upper pole down."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy

    # Only visual arrays can contain non-finite values outside the liquid.
    parts = re.split(r"(?m)(?=^SCALARS )", path.read_text(encoding="utf-8"))
    for i, part in enumerate(parts):
        if part.startswith(("SCALARS mixture_fraction_vis ", "SCALARS temperature_vis ")):
            parts[i] = re.sub(r"(?<!\S)[+-]?(?:inf|nan)(?!\S)", "0", part, flags=re.I)
    reader = vtk.vtkUnstructuredGridReader()
    reader.ReadFromInputStringOn()
    reader.SetInputString("".join(parts))
    reader.ReadAllScalarsOn()
    reader.Update()
    mesh = reader.GetOutput()
    if not mesh.GetNumberOfCells() or mesh.GetPointData().SetActiveScalars("f") < 0:
        raise ValueError(f"Missing mesh or f in {path}")
    contour = vtk.vtkContourFilter()
    contour.SetInputData(mesh)
    contour.SetValue(0, 0.5)
    clean = vtk.vtkCleanPolyData()
    clean.SetInputConnection(contour.GetOutputPort())
    clean.SetTolerance(1.e-7)
    strip = vtk.vtkStripper()
    strip.SetInputConnection(clean.GetOutputPort())
    strip.JoinContiguousSegmentsOn()
    strip.Update()
    poly = strip.GetOutput()
    npaths = poly.GetNumberOfCells()
    if not npaths:
        raise ValueError(f"No f=0.5 contour in {path}")
    points = vtk_to_numpy(poly.GetPoints().GetData())[:, :2]

    def lengths(ids):
        return np.linalg.norm(np.diff(points[ids], axis=0), axis=1)

    paths = []
    for i in range(npaths):
        cell = poly.GetCell(i)
        paths.append(np.array([cell.GetPointId(j) for j in range(cell.GetNumberOfPoints())]))
    ids = max(paths, key=lambda idx: lengths(idx).sum())
    if points[ids[0], 1] < points[ids[-1], 1]:
        ids = ids[::-1]
    ids = ids[np.r_[True, lengths(ids) > 1.e-10]]
    s = np.r_[0., np.cumsum(lengths(ids))]
    fields = []
    for name in ("f", "YF", "temp"):
        array = poly.GetPointData().GetArray(name)
        if array is None or not np.isfinite(vtk_to_numpy(array)).all():
            raise ValueError(f"Missing or invalid {name} in {path}")
        fields.append(vtk_to_numpy(array)[ids])
    return s, *fields, npaths


def csv_path(case, time):
    return DATA / "profiles" / f"MaT_{case}_t{time}_surface.csv"


def extract():
    records = json.loads((DATA / "manifest.json").read_text())
    if sorted((r["MaT"], r["tstar"]) for r in records) != [(c, t) for c in CASES for t in TIMES]:
        raise ValueError("Expected one VTK per MaT and time in data/manifest.json")
    profiles, report = {}, []
    for item in records:
        path = ROOT / item["vtk"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != item["sha256"]:
            raise ValueError(f"VTK checksum mismatch: {path}")
        s, f, yf, temp, npaths = interface(path)
        f = np.clip(f, 1.e-8, 1)
        grid = np.linspace(0, s[-1], 1601)
        fuel = np.interp(grid, s, np.clip(yf / f, 0, 1))
        temperature = np.interp(grid, s, temp / f)
        p = item["metadata"]
        sigma = (1 + (p["ratio"] - 1) * fuel
                 - p["gamma"] / p["sigma0"] * (temperature - p["T0"]))
        arc = 2 * grid  # VTK lengths use D, the plot uses R = D/2.
        if not np.isfinite(sigma).all() or not np.all(np.diff(arc) > 0):
            raise ValueError(f"Invalid profile for {path}")
        c, t = item["MaT"], item["tstar"]
        profiles[c, t] = (arc, sigma)
        report.append(dict(case_id=c, t_star=t, source=item["vtk"], surface_nodes=len(s),
                           surface_paths=npaths, samples=len(grid), arc_over_R=float(arc[-1]),
                           sigma_min=float(sigma.min()), sigma_max=float(sigma.max())))
    (DATA / "profiles").mkdir(exist_ok=True)
    for key, profile in profiles.items():
        np.savetxt(csv_path(*key), np.column_stack(profile), delimiter=",",
                   header="s_a_over_R,sigma_over_sigma_B", comments="")
    (DATA / "extraction_report.json").write_text(json.dumps(report, indent=2))


def plot():
    values = {(c, t): np.loadtxt(csv_path(c, t), delimiter=",", skiprows=1, unpack=True)
              for c in CASES for t in TIMES}
    xmax = float(np.ceil(max(x.max() for x, y in values.values())))
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "STIXGeneral"],
                         "mathtext.fontset": "stix", "axes.linewidth": 2, "legend.frameon": False,
                         "savefig.bbox": "tight", "savefig.pad_inches": 0.06})
    FIG.mkdir(exist_ok=True)

    def draw(ax, time, ylabel):
        for c, (label, color, style) in CASES.items():
            ax.plot(*values[c, time], color=color, ls=style, lw=3.2, label=rf"$Ma_T={label}$")
        ax.set(xlim=(0, xmax), xticks=np.arange(0, xmax + .1, 2),
               ylim=(.15, 1.05), yticks=np.arange(.2, 1.01, .2))
        ax.set_xlabel(r"$s_a/R$", fontsize=30)
        if ylabel:
            ax.set_ylabel(r"$\sigma/\sigma_B$", fontsize=30)
        ax.minorticks_on()
        ax.tick_params(which="major", direction="in", width=1.6, length=8, labelsize=24)
        ax.tick_params(which="minor", direction="in", width=1.2, length=4.5, labelsize=24)

    full, axes = plt.subplots(1, 3, figsize=(15., 5.7), sharey=True)
    for i, (letter, t) in enumerate(zip("abc", TIMES)):
        draw(axes[i], t, i == 0)
        axes[i].set_title(rf"({letter}) $t^*={t}$", fontsize=27, pad=10)
        single, ax = plt.subplots(figsize=(7.2, 6.5))
        draw(ax, t, True)
        ax.set_box_aspect(.8)
        single.subplots_adjust(left=.17, right=.985, bottom=.17, top=.985)
        single.savefig(FIG / f"surface_tension_{letter}_t{t}.png", dpi=600)
        plt.close(single)

    handles, labels = axes[0].get_legend_handles_labels()
    legend = dict(ncol=3, fontsize=30, handlelength=2.1, handletextpad=.55, columnspacing=1.2)
    full.legend(handles, labels, loc="upper center", bbox_to_anchor=(.52, 1.015), **legend)
    full.subplots_adjust(left=.085, right=.99, bottom=.20, top=.73, wspace=.12)
    full.savefig(FIG / "surface_tension.png", dpi=600)
    plt.close(full)
    key = plt.figure(figsize=(11, .85))
    box = key.legend(handles, labels, loc="center", **legend)
    key.canvas.draw()
    bounds = box.get_window_extent().transformed(key.dpi_scale_trans.inverted())
    key.savefig(FIG / "surface_tension_legend.png", dpi=600, bbox_inches=bounds.expanded(1.02, 1.10))
    plt.close(key)


def diagrams():
    """Optional arc-length illustrations using the archived t*=3 interface coordinates."""
    from matplotlib.collections import LineCollection
    from matplotlib.colors import LinearSegmentedColormap, Normalize

    ink = "#111111"

    def meridian(case):
        path = DATA / "surface_feedback" / f"MaT_{case}_t3_surface.csv"
        table = np.genfromtxt(path, delimiter=",", names=True)
        table = np.sort(table, order="s_R")
        return table["r_R"], table["z_R"], 58.6 * table["sigma_total"]

    def arrow(ax, i, j, color, width, size):
        ax.annotate("", (r[j], z[j]), (r[i], z[i]), zorder=9, arrowprops=dict(
            arrowstyle="-|>", color=color, linewidth=width, mutation_scale=size, shrinkA=0, shrinkB=0))

    def label(ax, i, text, x, y, size, color=ink):
        ax.annotate(text, (r[i], z[i]), (x, y), fontsize=size, ha="left", va="center",
                    arrowprops=dict(arrowstyle="->", linewidth=2 if size == 27 else 1.8, color=color))

    def save(fig, ax, name, xlim, ylim, pad):
        ax.set(xlim=xlim, ylim=ylim, aspect="equal")
        ax.axis("off")
        fig.savefig(out / name, dpi=600, pad_inches=pad, bbox_inches="tight")
        plt.close(fig)

    out = FIG / "diagrams"
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "STIXGeneral"],
                         "mathtext.fontset": "stix"})
    formula = r"$s_a(P)=\int_{\mathrm{upper\ pole}}^{P}\!\mathrm{d}\ell$"
    r, z, _ = meridian(0)
    orange = "#D55E00"
    fig, ax = plt.subplots(figsize=(8.2, 6.2))
    xy = np.r_[r, -r[::-1]], np.r_[z, z[::-1]]
    ax.fill(*xy, color="#E8EEF3")
    ax.plot(*xy, color=ink, lw=3)
    ax.plot(r, z, color=orange, lw=5)
    h = max(5, len(r) // 90)
    for frac in (.20, .48, .76):
        i = int(frac * (len(r) - 1))
        arrow(ax, i-h, i+h, orange, 2.8, 22)
    p = int(.57 * (len(r) - 1))
    for i, size, color, edge, lw in [(0, 85, ink, ink, 1), (-1, 75, "white", ink, 2),
                                     (p, 95, "white", orange, 2.5)]:
        ax.scatter(r[i], z[i], s=size, fc=color, ec=edge, lw=lw, zorder=8)
    label(ax, 0, r"$s_a=0$  (upper pole)", -2.05, z[0]+.25, 20)
    label(ax, -1, r"$s_a=L_a$  (lower pole)", -2.05, z[-1]-.23, 20)
    label(ax, p, formula, 1.55, z[p]-.46, 19, orange)
    ax.text(r[p]+.30, z[p]+.14, "$P$", fontsize=21, color=orange, va="center")
    ax.text(1.55, .6*z[0]+.4*z[-1], r"increasing $s_a$", fontsize=18, color=orange,
            rotation=-72, ha="center", va="center")
    save(fig, ax, "surface_arc_length_definition.png", (-2.2, 3.3), (z[-1]-.48, z[0]+.55), .08)

    r, z, sigma = meridian(900)
    palette = ["#a1132e", "#822549", "#633764", "#44497f", "#255b9b", "#066db6"]
    cmap = LinearSegmentedColormap.from_list("sigma", palette)
    for annotated in (False, True):
        fig, ax = plt.subplots(figsize=(8, 6.7) if annotated else (5.2, 6.4))
        if annotated:
            ax.fill(np.r_[-r[::-1], r[1:]], np.r_[z[::-1], z[1:]], color="#F1F1F1")
        for x in (r, -r):
            if annotated:
                ax.plot(x, z, color=ink, lw=16)
            pts = np.column_stack([x, z])
            curve = LineCollection(np.stack([pts[:-1], pts[1:]], axis=1), cmap=cmap,
                                   norm=Normalize(20, 70), linewidths=12 if annotated else 10,
                                   capstyle="round", joinstyle="round", zorder=5)
            curve.set_array(.5 * (sigma[:-1] + sigma[1:]))
            ax.add_collection(curve)
        if not annotated:
            fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
            save(fig, ax, "sigma_interface_contour_t3.png", (-r.max()-.1, r.max()+.1),
                 (z.min()-.1, z.max()+.1), .02)
            continue
        n = len(r)
        for i, j in ((.15, .22), (.69, .76)):
            arrow(ax, int(i*n), int(j*n), "white", 2.6, 21)
        p = int(.53 * (n-1))
        for i in (0, -1, p):
            ax.scatter(r[i], z[i], s=115 if i == p else 150, fc="white", ec=ink,
                       lw=2.3 if i == p else 2.6, zorder=11)
        label(ax, 0, "$s_a=0$", -1.72, z[0]+.18, 27)
        label(ax, -1, "$s_a=L_a$", -1.72, z[-1]-.20, 27)
        label(ax, p, r"$\sigma=\sigma(s_a)$", 1.72, z[p]+.18, 27)
        ax.text(0, .5, formula, fontsize=22, ha="center", va="center", color=ink, zorder=12)
        bar = fig.colorbar(curve, ax=ax, location="top", fraction=.06, pad=.025, shrink=.64)
        bar.set_label(r"$\sigma$ [mN/m]", fontsize=24, labelpad=6)
        bar.set_ticks([20, 30, 40, 50, 60, 70])
        bar.ax.tick_params(labelsize=20, width=1.3, length=6)
        bar.outline.set_linewidth(1.4)
        save(fig, ax, "sa_sigma_definition_t3.png", (-1.90, 3.05), (z[-1]-.42, z[0]+.43), .05)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--plot-only", action="store_true", help="Read existing data/profiles/*.csv")
    modes.add_argument("--diagrams", action="store_true", help="Draw only the three interface illustrations")
    args = parser.parse_args()
    if args.diagrams:
        diagrams()
        print(f"3 diagrams in {FIG / 'diagrams'}")
    else:
        if not args.plot_only:
            extract()
        plot()
        print(f"9 profiles in {DATA / 'profiles'}\n5 figures in {FIG}")
