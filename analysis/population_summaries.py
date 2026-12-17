#!/usr/bin/env python3
"""Create descriptive population, vertical-layer, and DBH-class summaries."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


SPECIES_ORDER = [
    "Trema orientalis",
    "Mallotus paniculatus var. paniculatus",
    "Rhus chinensis var. roxburghii",
    "Hibiscus taiwanensis",
    "Litsea cubeba",
]
TREE_YEARS = [2017, 2019, 2021, 2023, 2025]
REGENERATION_YEARS = [2017, 2019, 2023, 2025]
TREE_LAYERS = ["shrub", "subcanopy", "canopy", "unclassified"]
REGENERATION_LAYERS = ["seedling", "sapling"]
BIN_EDGES = np.array([1.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, np.inf])
BIN_LABELS = ["1-<5", "5-<10", "10-<15", "15-<20", "20-<25", "25-<30", ">=30"]


def population_vertical_summary(data: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for year in TREE_YEARS:
        for species in SPECIES_ORDER:
            group = data[(data["census_year"] == year) & (data["species"] == species)]
            row: dict[str, object] = {
                "census_year": year,
                "species": species,
                "live_stems_n": len(group),
            }
            for layer in TREE_LAYERS:
                count = int((group["vertical_layer"] == layer).sum())
                row[f"{layer}_n"] = count
                row[f"{layer}_proportion"] = count / len(group) if len(group) else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def regeneration_summary(data: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for year in REGENERATION_YEARS:
        annual_total = int((data["census_year"] == year).sum())
        for species in SPECIES_ORDER:
            group = data[(data["census_year"] == year) & (data["species"] == species)]
            row: dict[str, object] = {
                "census_year": year,
                "species": species,
                "natural_regeneration_n": len(group),
                "proportion_of_five_species_annual_regeneration": (
                    len(group) / annual_total if annual_total else np.nan
                ),
            }
            for layer in REGENERATION_LAYERS:
                count = int((group["regeneration_layer"] == layer).sum())
                row[f"{layer}_n"] = count
                row[f"{layer}_proportion"] = count / len(group) if len(group) else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def dbh_class_summary(data: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for year in TREE_YEARS:
        for species in SPECIES_ORDER:
            group = data[(data["census_year"] == year) & (data["species"] == species)]
            dbh = pd.to_numeric(group["dbh_cm"], errors="coerce").dropna().to_numpy(float)
            dbh = dbh[dbh >= 1.0]
            counts, _ = np.histogram(dbh, bins=BIN_EDGES)
            denominator = int(counts.sum())
            for label, count in zip(BIN_LABELS, counts, strict=True):
                rows.append(
                    {
                        "census_year": year,
                        "species": species,
                        "valid_dbh_n": denominator,
                        "dbh_class_cm": label,
                        "count": int(count),
                        "proportion": count / denominator if denominator else np.nan,
                    }
                )
    return pd.DataFrame(rows)


def run(tree_path: Path, regeneration_path: Path, output_directory: Path) -> None:
    trees = pd.read_csv(tree_path, dtype={"tree_id": str})
    regeneration = pd.read_csv(regeneration_path, dtype={"recruit_id": str})
    output_directory.mkdir(parents=True, exist_ok=True)
    population_vertical_summary(trees).to_csv(
        output_directory / "population_vertical_summary.csv", index=False, float_format="%.12g"
    )
    regeneration_summary(regeneration).to_csv(
        output_directory / "natural_regeneration_summary.csv", index=False, float_format="%.12g"
    )
    dbh_class_summary(trees).to_csv(
        output_directory / "dbh_class_summary_five_species.csv", index=False, float_format="%.12g"
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--trees", type=Path, default=Path("data/live_tree_census_five_species.csv")
    )
    parser.add_argument(
        "--regeneration", type=Path, default=Path("data/natural_regeneration_census.csv")
    )
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    run(args.trees, args.regeneration, args.output)


if __name__ == "__main__":
    main()
