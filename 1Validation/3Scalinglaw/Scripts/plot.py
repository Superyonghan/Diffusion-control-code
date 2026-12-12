"""Draw the scaling-law plot from data/sigma2_over_sigma1_{2,5}.csv."""
import csv
from pathlib import Path

from extract_fronts import (
    CASE_GAMMA_TILDE, PROJECT, ScalingPoint, coordinate_csv, fit_power_law, plot_scaling,
)
from publication_style import install


def load_points(path: Path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return [
            ScalingPoint(float(row["t_hat"]), float(row["length_hat"]))
            for row in csv.DictReader(f)
        ]


def main(data_dir=PROJECT / "data", figure_dir=PROJECT / "figure"):
    groups = {case: load_points(coordinate_csv(data_dir, case)) for case in CASE_GAMMA_TILDE}
    figure_dir.mkdir(parents=True, exist_ok=True)
    install()
    plot_scaling(groups, figure_dir / "scaling_law.png", figure_dir / "scaling_law.pdf")

    with (data_dir / "power_law_diagnostic.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["case", "prefactor", "fitted_exponent", "R_squared", "n_late_samples"])
        for case, points in groups.items():
            writer.writerow([case, *fit_power_law(points)])
    print(f"Read {sum(map(len, groups.values()))} rows from {data_dir}. Saved plots in {figure_dir}.")


if __name__ == "__main__":
    main()
