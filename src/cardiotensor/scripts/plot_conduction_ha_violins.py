#!/usr/bin/env python3
"""Create a publication-style ΔHA or Δ3D violin plot from multiple per-voxel CSV files."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def _load_delta(
    path: Path, z_bounds: tuple[float, float, bool] | None = None
) -> tuple[np.ndarray, str]:
    """Load the available HA or 3D angular-difference column."""
    with path.open(newline="") as handle:
        header = next(csv.reader(handle), None)
    candidates = ("delta_3d_deg", "delta_ha_deg")
    metric = next((name for name in candidates if header and name in header), None)
    if metric is None:
        raise ValueError(f"{path} contains neither delta_3d_deg nor delta_ha_deg")
    column = header.index(metric)
    if z_bounds is None:
        values = np.loadtxt(
            path, delimiter=",", skiprows=1, usecols=column,
            dtype=np.float32, ndmin=1,
        )
        values = values[np.isfinite(values)]
    else:
        if "z" not in header:
            raise ValueError(f"{path} does not contain a z column")
        data = np.loadtxt(
            path, delimiter=",", skiprows=1,
            usecols=(header.index("z"), column), dtype=np.float32, ndmin=2,
        )
        lower, upper, include_upper = z_bounds
        keep = np.isfinite(data).all(axis=1) & (data[:, 0] >= lower)
        keep &= data[:, 0] <= upper if include_upper else data[:, 0] < upper
        values = data[keep, 1]
    if values.size == 0:
        raise ValueError(f"{path} contains no finite angular differences")
    return values, metric


def script() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--csv",
        action="append",
        nargs=2,
        metavar=("LABEL", "PATH"),
        required=True,
        help="component label and per_voxel.csv path; repeat for each component",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("conduction_ha_violin.png"),
        help="output figure (.png, .pdf, .svg, etc.)",
    )
    parser.add_argument(
        "--summary-csv",
        type=Path,
        default=None,
        help="statistics table path (default: <output>_summary.csv)",
    )
    parser.add_argument(
        "--max-plot-points",
        type=int,
        default=200_000,
        help="maximum randomly sampled values per violin; 0 uses all (default: 200000)",
    )
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--title", default="Conduction-system orientation difference")
    parser.add_argument(
        "--split-z", action="append", default=[], metavar="LABEL",
        help="split this --csv label into equal basal, mid, and apical Z thirds",
    )
    parser.add_argument(
        "--z-direction", choices=("increasing", "decreasing"),
        default="increasing",
        help="base-to-apex Z direction; increasing means low Z is basal",
    )
    parser.add_argument(
        "--colors",
        nargs="+",
        default=None,
        help="optional color per component (names or hex values)",
    )
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument(
        "--show",
        action="store_true",
        help="open an interactive window after saving the figure",
    )
    args = parser.parse_args()

    if args.max_plot_points < 0:
        raise ValueError("--max-plot-points must be non-negative")
    csv_entries: list[tuple[str, str, tuple[float, float, bool] | None]] = []
    requested_splits = set(args.split_z)
    available_labels = {label for label, _ in args.csv}
    missing_splits = requested_splits - available_labels
    if missing_splits:
        raise ValueError(
            "--split-z label(s) did not match --csv: "
            + ", ".join(sorted(missing_splits))
        )
    for label, raw_path in args.csv:
        if label not in requested_splits:
            csv_entries.append((label, raw_path, None))
            continue
        path = Path(raw_path)
        with path.open(newline="") as handle:
            header = next(csv.reader(handle), None)
        if not header or "z" not in header:
            raise ValueError(f"{path} does not contain a z column")
        z_values = np.loadtxt(
            path, delimiter=",", skiprows=1, usecols=header.index("z"),
            dtype=np.float32, ndmin=1,
        )
        z_values = z_values[np.isfinite(z_values)]
        if z_values.size == 0 or float(z_values.max()) <= float(z_values.min()):
            raise ValueError(f"Cannot split {label}: invalid or zero Z extent")
        edges = np.linspace(float(z_values.min()), float(z_values.max()), 4)
        regions = (
            ("basal", "mid", "apical")
            if args.z_direction == "increasing"
            else ("apical", "mid", "basal")
        )
        print(
            f"[violin] {label} Z thirds: {edges.tolist()} "
            f"({args.z_direction})", flush=True,
        )
        for index, region in enumerate(regions):
            csv_entries.append((
                f"{label} {region}", raw_path,
                (float(edges[index]), float(edges[index + 1]), index == 2),
            ))

    if args.colors is not None and len(args.colors) != len(csv_entries):
        raise ValueError(
            "--colors must provide exactly one color per displayed violin"
        )

    rng = np.random.default_rng(args.seed)
    labels: list[str] = []
    plot_values: list[np.ndarray] = []
    rows: list[dict[str, float | int | str]] = []
    selected_metric: str | None = None
    for label, raw_path, z_bounds in csv_entries:
        path = Path(raw_path)
        print(f"[violin] Loading {label}: {path}", flush=True)
        values, metric = _load_delta(path, z_bounds)
        if selected_metric is None:
            selected_metric = metric
        elif metric != selected_metric:
            raise ValueError(
                "All input CSV files must contain the same metric; "
                f"received {selected_metric} and {metric}"
            )
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        rows.append(
            {
                "component": label,
                "metric": metric,
                "n_voxels": int(values.size),
                "mean_delta_deg": float(np.mean(values, dtype=np.float64)),
                "std_delta_deg": float(np.std(values, dtype=np.float64)),
                "median_delta_deg": float(median),
                "q1_delta_deg": float(q1),
                "q3_delta_deg": float(q3),
                "percent_above_30_deg": float(100 * np.mean(values > 30)),
                "percent_above_45_deg": float(100 * np.mean(values > 45)),
            }
        )
        if args.max_plot_points and values.size > args.max_plot_points:
            indices = rng.choice(values.size, args.max_plot_points, replace=False)
            values = values[indices]
            print(f"[violin]   plotting a random sample of {values.size:,} values", flush=True)
        labels.append(label)
        plot_values.append(values)

    colors = args.colors or [plt.get_cmap("tab10")(i) for i in range(len(labels))]
    positions = np.arange(1, len(labels) + 1)
    fig_width = max(6.5, 1.25 * len(labels) + 2.5)
    fig, ax = plt.subplots(figsize=(fig_width, 5.5))
    parts = ax.violinplot(
        plot_values,
        positions=positions,
        widths=0.8,
        showmeans=False,
        showmedians=False,
        showextrema=False,
        points=200,
    )
    for body, color in zip(parts["bodies"], colors, strict=True):
        body.set_facecolor(color)
        body.set_edgecolor("black")
        body.set_alpha(0.82)
        body.set_linewidth(1.4)

    medians = np.array([row["median_delta_deg"] for row in rows], dtype=float)
    q1 = np.array([row["q1_delta_deg"] for row in rows], dtype=float)
    q3 = np.array([row["q3_delta_deg"] for row in rows], dtype=float)
    iqr_errors = np.vstack((medians - q1, q3 - medians))
    ax.errorbar(
        positions,
        medians,
        yerr=iqr_errors,
        fmt="o",
        markersize=6.5,
        markerfacecolor="white",
        markeredgecolor="black",
        markeredgewidth=1.3,
        color="black",
        linewidth=1.6,
        capsize=7,
        capthick=1.6,
        zorder=4,
    )
    ylabel = (
        "Δ3D (degrees)"
        if selected_metric == "delta_3d_deg"
        else "ΔHA (degrees)"
    )
    ax.set_ylim(0, 90)
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, fontsize=11, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=13, fontweight="bold")
    ax.set_title(args.title, fontsize=14, fontweight="bold", pad=10)
    ax.tick_params(axis="both", labelsize=11, width=1.2)
    for spine in ax.spines.values():
        spine.set_linewidth(1.2)
    ax.grid(axis="y", color="0.85", linewidth=0.7, alpha=0.65)
    ax.set_axisbelow(True)
    fig.tight_layout()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=args.dpi, bbox_inches="tight")
    if args.output.suffix.lower() != ".pdf":
        fig.savefig(args.output.with_suffix(".pdf"), bbox_inches="tight")
    if args.output.suffix.lower() != ".svg":
        fig.savefig(args.output.with_suffix(".svg"), bbox_inches="tight")
    if args.show:
        print("[violin] Opening interactive figure window", flush=True)
        plt.show()
    plt.close(fig)

    summary_path = args.summary_csv or args.output.with_name(
        f"{args.output.stem}_summary.csv"
    )
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"[violin] Saved figure: {args.output}", flush=True)
    print(f"[violin] Saved statistics: {summary_path}", flush=True)


if __name__ == "__main__":
    script()
