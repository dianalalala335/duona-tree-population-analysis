#!/usr/bin/env python3
"""Validate deterministic Weibull estimates against the archived original results."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


DETERMINISTIC_COLUMNS = [
    "n",
    "mean_dbh_cm",
    "median_dbh_cm",
    "shape_k",
    "scale_lambda",
    "fitted_mode_cm",
    "fitted_skewness",
    "lrt_p_k_equals_1",
    "delta_aic_exponential_minus_weibull",
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observed", type=Path, default=Path("outputs/weibull_results.csv"))
    parser.add_argument(
        "--reference", type=Path, default=Path("reference/original_weibull_results.csv")
    )
    parser.add_argument("--tolerance", type=float, default=1e-5)
    args = parser.parse_args()

    observed = pd.read_csv(args.observed)
    reference = pd.read_csv(args.reference)
    merged = observed.merge(reference, on=["species", "census_year"], suffixes=("_new", "_ref"))
    failures: list[str] = []
    for column in DETERMINISTIC_COLUMNS:
        new = pd.to_numeric(merged[f"{column}_new"])
        ref = pd.to_numeric(merged[f"{column}_ref"])
        if not np.allclose(new, ref, rtol=args.tolerance, atol=args.tolerance, equal_nan=True):
            max_difference = float(np.nanmax(np.abs(new - ref)))
            failures.append(f"{column}: maximum absolute difference {max_difference:.6g}")

    if failures:
        raise SystemExit("Validation failed:\n" + "\n".join(failures))
    print(
        "Validation passed: all deterministic estimates match the archived original "
        f"results within tolerance {args.tolerance:g}."
    )
    print(
        "Bootstrap confidence limits and P values are stochastic summaries and are "
        "not included in this exact-value validation."
    )


if __name__ == "__main__":
    main()
