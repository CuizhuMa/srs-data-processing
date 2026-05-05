#!/usr/bin/env python3
"""Unified SRS micro/nanoplastics data processing and plotting pipeline."""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

POLYMER_ORDER = ["PA66", "PE", "PET", "PMMA", "PP", "PS", "PVC"]
POLYMER_COLORS = {
    "PA66": "#6B8EAE",
    "PE": "#8CB369",
    "PET": "#C8A15A",
    "PMMA": "#B86A6A",
    "PP": "#7B6FA6",
    "PS": "#5AA6A6",
    "PVC": "#8A8A8A",
}
POLYMER_DENSITY_G_CM3 = {
    "PVC": 1.38,
    "PA66": 1.14,
    "PMMA": 1.19,
    "PS": 1.05,
    "PE": 0.94,
    "PET": 1.38,
    "PP": 0.91,
}

BLANK_FILE = "Fareo_21B blank.csv"
PIXEL_TO_UM = 0.199
FOV_TO_FILTER_FACTOR = 411
SAMPLE_VOLUME_L = 0.1


def extract_data1(data_dir: Path) -> Path:
    output_csv = data_dir / "data1.csv"
    csv_files = sorted(
        path
        for path in data_dir.glob("*.csv")
        if path.name not in {
            "data1.csv",
            "data2_blank extraction.csv",
            "data3_counts_per_L.csv",
            "data4_ng_per_L.csv",
        }
        and not path.name.startswith("data")
        and not path.name.startswith(".")
    )

    with output_csv.open("w", encoding="utf-8", newline="") as out_fh:
        writer = csv.DictWriter(
            out_fh,
            fieldnames=[
                "file_name",
                "particle_id",
                "minferet_diameter",
                "maxferet_diameter",
                "polymer",
            ],
        )
        writer.writeheader()
        rows_written = 0

        for csv_file in csv_files:
            with csv_file.open("r", encoding="utf-8-sig", newline="") as in_fh:
                reader = csv.DictReader(in_fh)
                required = {"MinFeretDiameter", "MaxFeretDiameter", "Polymer"}
                missing = required - set(reader.fieldnames or [])
                if missing:
                    raise ValueError(f"{csv_file.name} missing columns: {', '.join(sorted(missing))}")

                for particle_id, row in enumerate(reader, start=1):
                    writer.writerow(
                        {
                            "file_name": csv_file.name,
                            "particle_id": particle_id,
                            "minferet_diameter": row["MinFeretDiameter"],
                            "maxferet_diameter": row["MaxFeretDiameter"],
                            "polymer": row["Polymer"],
                        }
                    )
                    rows_written += 1

    print(f"data1: wrote {rows_written} particles from {len(csv_files)} CSV files")
    return output_csv


def blank_extract_counts(data_dir: Path) -> Path:
    input_csv = data_dir / "data1.csv"
    output_csv = data_dir / "data2_blank extraction.csv"
    blank_counts: Counter[str] = Counter()
    sample_counts: dict[str, Counter[str]] = defaultdict(Counter)

    with input_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            polymer = row["polymer"].strip().upper()
            if row["file_name"] == BLANK_FILE:
                blank_counts[polymer] += 1
            else:
                sample_counts[row["file_name"]][polymer] += 1

    if not blank_counts:
        raise ValueError(f"Blank sample not found: {BLANK_FILE}")

    all_polymers = sorted(set(POLYMER_ORDER) | set(blank_counts))
    with output_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["file_name", "polymer", "raw_count", "blank_count", "net_count"])
        writer.writeheader()
        rows_written = 0
        for file_name in sorted(sample_counts):
            for polymer in all_polymers:
                raw_count = sample_counts[file_name][polymer]
                blank_count = blank_counts[polymer]
                writer.writerow(
                    {
                        "file_name": file_name,
                        "polymer": polymer,
                        "raw_count": raw_count,
                        "blank_count": blank_count,
                        "net_count": max(raw_count - blank_count, 0),
                    }
                )
                rows_written += 1

    print(f"data2: wrote {rows_written} blank-extracted count rows")
    return output_csv


def calculate_number_concentration(data_dir: Path) -> Path:
    input_csv = data_dir / "data2_blank extraction.csv"
    output_csv = data_dir / "data3_counts_per_L.csv"
    factor = FOV_TO_FILTER_FACTOR / SAMPLE_VOLUME_L
    rows: list[dict[str, str | int | float]] = []
    totals: dict[str, float] = defaultdict(float)

    with input_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            net_count = int(row["net_count"])
            counts_per_l = net_count * factor
            totals[row["file_name"]] += counts_per_l
            rows.append(
                {
                    "file_name": row["file_name"],
                    "polymer": row["polymer"],
                    "net_count": net_count,
                    "counts_per_L": counts_per_l,
                }
            )

    for file_name, total in totals.items():
        rows.append({"file_name": file_name, "polymer": "TOTAL", "net_count": "", "counts_per_L": total})

    rows.sort(key=lambda row: (str(row["file_name"]), str(row["polymer"]) == "TOTAL", str(row["polymer"])))
    with output_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "file_name",
                "polymer",
                "net_count",
                "counts_per_L",
                "fov_to_filter_factor",
                "sample_volume_L",
            ],
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    **row,
                    "counts_per_L": f"{float(row['counts_per_L']):.8g}",
                    "fov_to_filter_factor": FOV_TO_FILTER_FACTOR,
                    "sample_volume_L": SAMPLE_VOLUME_L,
                }
            )

    print(f"data3: wrote {len(rows)} number-concentration rows")
    return output_csv


def particle_mass_ng(row: dict[str, str]) -> float:
    polymer = row["polymer"].strip().upper()
    min_feret_um = float(row["minferet_diameter"]) * PIXEL_TO_UM
    max_feret_um = float(row["maxferet_diameter"]) * PIXEL_TO_UM
    diameter_um = (min_feret_um + max_feret_um) / 2
    radius_um = diameter_um / 2
    volume_um3 = (4 / 3) * math.pi * radius_um**3
    return POLYMER_DENSITY_G_CM3[polymer] * volume_um3 * 1e-3


def calculate_mass_concentration(data_dir: Path) -> Path:
    input_csv = data_dir / "data1.csv"
    output_csv = data_dir / "data4_ng_per_L.csv"
    factor = FOV_TO_FILTER_FACTOR / SAMPLE_VOLUME_L
    blank_mass: dict[str, float] = defaultdict(float)
    sample_mass: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))

    with input_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            polymer = row["polymer"].strip().upper()
            mass_ng = particle_mass_ng(row)
            if row["file_name"] == BLANK_FILE:
                blank_mass[polymer] += mass_ng
            else:
                sample_mass[row["file_name"]][polymer] += mass_ng

    if not blank_mass:
        raise ValueError(f"Blank sample not found: {BLANK_FILE}")

    rows: list[dict[str, str | float]] = []
    totals: dict[str, float] = defaultdict(float)
    for file_name in sorted(sample_mass):
        for polymer in POLYMER_ORDER:
            raw_mass_ng = sample_mass[file_name][polymer]
            blank_mass_ng = blank_mass[polymer]
            net_mass_ng = max(raw_mass_ng - blank_mass_ng, 0)
            mass_ng_per_l = net_mass_ng * factor
            totals[file_name] += mass_ng_per_l
            rows.append(
                {
                    "file_name": file_name,
                    "polymer": polymer,
                    "raw_mass_ng": raw_mass_ng,
                    "blank_mass_ng": blank_mass_ng,
                    "net_mass_ng": net_mass_ng,
                    "mass_ng_per_L": mass_ng_per_l,
                }
            )

    for file_name, total in totals.items():
        rows.append(
            {
                "file_name": file_name,
                "polymer": "TOTAL",
                "raw_mass_ng": "",
                "blank_mass_ng": "",
                "net_mass_ng": "",
                "mass_ng_per_L": total,
            }
        )

    rows.sort(key=lambda row: (str(row["file_name"]), str(row["polymer"]) == "TOTAL", str(row["polymer"])))
    with output_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "file_name",
                "polymer",
                "raw_mass_ng",
                "blank_mass_ng",
                "net_mass_ng",
                "mass_ng_per_L",
                "pixel_to_um",
                "diameter_model",
                "fov_to_filter_factor",
                "sample_volume_L",
            ],
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    **row,
                    "raw_mass_ng": format_number(row["raw_mass_ng"]),
                    "blank_mass_ng": format_number(row["blank_mass_ng"]),
                    "net_mass_ng": format_number(row["net_mass_ng"]),
                    "mass_ng_per_L": format_number(row["mass_ng_per_L"]),
                    "pixel_to_um": PIXEL_TO_UM,
                    "diameter_model": "mean_feret",
                    "fov_to_filter_factor": FOV_TO_FILTER_FACTOR,
                    "sample_volume_L": SAMPLE_VOLUME_L,
                }
            )

    print(f"data4: wrote {len(rows)} mass-concentration rows")
    return output_csv


def format_number(value: str | float) -> str:
    if value == "":
        return ""
    return f"{float(value):.8g}"


def group_label(file_name: str) -> str:
    match = re.search(r"(\d+)\s*(SW|TW|W)", file_name, flags=re.IGNORECASE)
    if not match:
        return Path(file_name).stem
    return f"{int(match.group(1))}{match.group(2).upper()}"


def group_sort_key(label: str) -> tuple[int, str]:
    match = re.match(r"(\d+)([A-Z]+)", label)
    if not match:
        return (10**9, label)
    return (int(match.group(1)), match.group(2))


def configure_plot_style() -> None:
    import matplotlib as mpl

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "font.size": 7,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.linewidth": 0.8,
            "legend.frameon": False,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
        }
    )


def plot_stacked_bar(data_dir: Path, input_name: str, value_column: str, ylabel: str, output_base: str) -> Path:
    import matplotlib.pyplot as plt
    import pandas as pd

    configure_plot_style()
    input_csv = data_dir / input_name
    output_path = data_dir / output_base
    group_map_csv = data_dir / f"{output_base}_sampling_site_groups.csv"

    df = pd.read_csv(input_csv)
    df = df[df["polymer"] != "TOTAL"].copy()
    df["group"] = df["file_name"].map(group_label)
    df[value_column] = pd.to_numeric(df[value_column], errors="coerce").fillna(0)

    group_map = (
        df[["file_name", "group"]]
        .drop_duplicates()
        .sort_values("group", key=lambda col: col.map(group_sort_key))
    )
    group_map.to_csv(group_map_csv, index=False)
    print("Sampling site group extraction:")
    for item in group_map.itertuples(index=False):
        print(f"  {item.file_name} -> {item.group}")

    plot_df = (
        df.pivot_table(index="group", columns="polymer", values=value_column, aggfunc="sum", fill_value=0)
        .reindex(columns=POLYMER_ORDER, fill_value=0)
        .sort_index(key=lambda idx: idx.map(group_sort_key))
    )

    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    x = range(len(plot_df.index))
    bottom = [0.0] * len(plot_df.index)
    for polymer in POLYMER_ORDER:
        values = plot_df[polymer].to_numpy(dtype=float)
        ax.bar(
            x,
            values,
            bottom=bottom,
            width=0.72,
            color=POLYMER_COLORS[polymer],
            edgecolor="white",
            linewidth=0.3,
            label=polymer,
        )
        bottom = [b + v for b, v in zip(bottom, values)]

    ax.set_xticks(list(x))
    ax.set_xticklabels(plot_df.index, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylabel(ylabel)
    ax.set_xlabel("Sampling sites")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    ax.margins(x=0.01)
    ax.legend(
        ncol=len(POLYMER_ORDER),
        loc="upper center",
        bbox_to_anchor=(0.5, 1.17),
        columnspacing=0.9,
        handlelength=1.2,
        handletextpad=0.35,
    )
    fig.tight_layout()
    for ext in ["svg", "pdf", "png", "tiff"]:
        dpi = 600 if ext in {"png", "tiff"} else None
        fig.savefig(f"{output_path}.{ext}", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"plot: wrote {output_path}.[svg/pdf/png/tiff]")
    return output_path


def run_all(data_dir: Path) -> None:
    extract_data1(data_dir)
    blank_extract_counts(data_dir)
    calculate_number_concentration(data_dir)
    calculate_mass_concentration(data_dir)
    plot_stacked_bar(data_dir, "data3_counts_per_L.csv", "counts_per_L", "MNPs concentration (counts/L)", "data3_counts_per_L_bar")
    plot_stacked_bar(data_dir, "data4_ng_per_L.csv", "mass_ng_per_L", "MNPs concentration (ng/L)", "data4_ng_per_L_bar")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Process and plot SRS MNPs data.")
    parser.add_argument("command", choices=["all", "data1", "data2", "data3", "data4", "plot-counts", "plot-mass"])
    parser.add_argument("--data-dir", type=Path, required=True, help="Folder containing SRS CSV files.")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    data_dir = args.data_dir.expanduser()
    if args.command == "all":
        run_all(data_dir)
    elif args.command == "data1":
        extract_data1(data_dir)
    elif args.command == "data2":
        blank_extract_counts(data_dir)
    elif args.command == "data3":
        calculate_number_concentration(data_dir)
    elif args.command == "data4":
        calculate_mass_concentration(data_dir)
    elif args.command == "plot-counts":
        plot_stacked_bar(data_dir, "data3_counts_per_L.csv", "counts_per_L", "MNPs concentration (counts/L)", "data3_counts_per_L_bar")
    elif args.command == "plot-mass":
        plot_stacked_bar(data_dir, "data4_ng_per_L.csv", "mass_ng_per_L", "MNPs concentration (ng/L)", "data4_ng_per_L_bar")


if __name__ == "__main__":
    main()
