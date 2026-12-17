#!/usr/bin/env python3
"""Fit left-truncated Weibull models to DBH measurements.

The model is a two-parameter Weibull distribution conditioned on DBH >= 1 cm.
It reproduces the formal distribution analysis described in the manuscript.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import gamma, gammaincc
from scipy.stats import chi2


LOWER_TRUNCATION_CM = 1.0
BIN_EDGES = np.array([1.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, np.inf])
BIN_LABELS = ["1-<5", "5-<10", "10-<15", "15-<20", "20-<25", "25-<30", ">=30"]
SPECIES_ORDER = [
    "Trema orientalis",
    "Mallotus paniculatus var. paniculatus",
    "Rhus chinensis var. roxburghii",
]
YEAR_ORDER = [2017, 2019, 2021, 2023, 2025]


def log_likelihood(x: np.ndarray, k: float, lam: float, lower: float) -> float:
    """Conditional Weibull log-likelihood for observations x >= lower."""
    n = x.size
    return float(
        n * np.log(k)
        - n * k * np.log(lam)
        + (k - 1.0) * np.log(x).sum()
        - np.sum((x / lam) ** k)
        + n * (lower / lam) ** k
    )


def fit_truncated_weibull(
    x: np.ndarray, lower: float = LOWER_TRUNCATION_CM
) -> tuple[float, float, float]:
    """Return maximum-likelihood estimates (k, lambda, log-likelihood).

    For a fixed k, lambda has a closed-form profile estimate:
    lambda**k = mean(x**k) - lower**k. The remaining one-dimensional
    optimization is performed on log(k).
    """
    x = np.asarray(x, dtype=float)
    if x.size < 2 or np.any(~np.isfinite(x)) or np.any(x < lower):
        raise ValueError("x must contain at least two finite observations >= lower")

    def profile_negative_log_likelihood(log_k: float) -> float:
        k = float(np.exp(log_k))
        scale_power = float(np.mean(x**k) - lower**k)
        if not np.isfinite(scale_power) or scale_power <= 0:
            return np.inf
        lam = scale_power ** (1.0 / k)
        return -log_likelihood(x, k, lam, lower)

    fit = minimize_scalar(
        profile_negative_log_likelihood,
        bounds=(np.log(0.05), np.log(20.0)),
        method="bounded",
        options={"xatol": 1e-12},
    )
    if not fit.success:
        raise RuntimeError(f"Weibull optimization failed: {fit.message}")
    k = float(np.exp(fit.x))
    lam = float((np.mean(x**k) - lower**k) ** (1.0 / k))
    return k, lam, log_likelihood(x, k, lam, lower)


def truncated_cdf(
    x: np.ndarray, k: float, lam: float, lower: float = LOWER_TRUNCATION_CM
) -> np.ndarray:
    """CDF of a Weibull distribution conditioned on X >= lower."""
    x = np.asarray(x, dtype=float)
    cdf = 1.0 - np.exp((lower / lam) ** k - (x / lam) ** k)
    return np.where(x < lower, 0.0, cdf)


def sample_truncated_weibull(
    rng: np.random.Generator,
    n: int,
    k: float,
    lam: float,
    lower: float = LOWER_TRUNCATION_CM,
) -> np.ndarray:
    """Draw samples using the inverse conditional CDF."""
    u = rng.random(n)
    threshold = (lower / lam) ** k
    return lam * (threshold - np.log1p(-u)) ** (1.0 / k)


def ks_ad_statistics(
    x: np.ndarray, k: float, lam: float, lower: float = LOWER_TRUNCATION_CM
) -> tuple[float, float]:
    """Return one-sample Kolmogorov-Smirnov and Anderson-Darling statistics."""
    z = np.sort(truncated_cdf(x, k, lam, lower))
    n = z.size
    i = np.arange(1, n + 1, dtype=float)
    eps = np.finfo(float).eps
    z = np.clip(z, eps, 1.0 - eps)
    d_plus = np.max(i / n - z)
    d_minus = np.max(z - (i - 1.0) / n)
    ks = float(max(d_plus, d_minus))
    ad = float(-n - np.mean((2.0 * i - 1.0) * (np.log(z) + np.log(1.0 - z[::-1]))))
    return ks, ad


def bootstrap_parameter_ci(
    x: np.ndarray,
    rng: np.random.Generator,
    repetitions: int,
    lower: float = LOWER_TRUNCATION_CM,
) -> tuple[float, float]:
    """Nonparametric percentile confidence interval for shape k."""
    estimates = np.empty(repetitions, dtype=float)
    for index in range(repetitions):
        sample = rng.choice(x, size=x.size, replace=True)
        estimates[index] = fit_truncated_weibull(sample, lower)[0]
    return tuple(np.percentile(estimates, [2.5, 97.5]))


def parametric_gof_bootstrap(
    x: np.ndarray,
    k: float,
    lam: float,
    rng: np.random.Generator,
    repetitions: int,
    lower: float = LOWER_TRUNCATION_CM,
) -> tuple[float, float]:
    """Parametric-bootstrap P values with model refitting for KS and AD."""
    observed_ks, observed_ad = ks_ad_statistics(x, k, lam, lower)
    exceed_ks = 0
    exceed_ad = 0
    for _ in range(repetitions):
        sample = sample_truncated_weibull(rng, x.size, k, lam, lower)
        sample_k, sample_lam, _ = fit_truncated_weibull(sample, lower)
        sample_ks, sample_ad = ks_ad_statistics(sample, sample_k, sample_lam, lower)
        exceed_ks += sample_ks >= observed_ks
        exceed_ad += sample_ad >= observed_ad
    denominator = repetitions + 1.0
    return (exceed_ks + 1.0) / denominator, (exceed_ad + 1.0) / denominator


def truncated_mode_and_skewness(
    k: float, lam: float, lower: float = LOWER_TRUNCATION_CM
) -> tuple[float, float]:
    """Return mode and skewness of the left-truncated distribution."""
    if k <= 1.0:
        mode = lower
    else:
        mode = max(lower, lam * ((k - 1.0) / k) ** (1.0 / k))

    threshold = (lower / lam) ** k

    def raw_moment(order: int) -> float:
        shape = 1.0 + order / k
        upper_incomplete_gamma = gamma(shape) * gammaincc(shape, threshold)
        return float(lam**order * np.exp(threshold) * upper_incomplete_gamma)

    mean = raw_moment(1)
    second = raw_moment(2)
    third = raw_moment(3)
    variance = second - mean**2
    skewness = (third - 3.0 * mean * second + 2.0 * mean**3) / variance**1.5
    return float(mode), float(skewness)


def model_comparison(
    x: np.ndarray,
    free_log_likelihood: float,
    lower: float = LOWER_TRUNCATION_CM,
) -> tuple[float, float]:
    """Compare the Weibull model with the k=1 truncated exponential model."""
    lambda_null = float(np.mean(x) - lower)
    null_log_likelihood = log_likelihood(x, 1.0, lambda_null, lower)
    likelihood_ratio = 2.0 * (free_log_likelihood - null_log_likelihood)
    p_value = float(chi2.sf(max(likelihood_ratio, 0.0), df=1))
    aic_weibull = 2.0 * 2.0 - 2.0 * free_log_likelihood
    aic_exponential = 2.0 * 1.0 - 2.0 * null_log_likelihood
    return p_value, float(aic_exponential - aic_weibull)


def fitted_bin_probabilities(k: float, lam: float) -> np.ndarray:
    """Conditional model probability in each 5-cm DBH class."""
    finite_edges = BIN_EDGES[np.isfinite(BIN_EDGES)]
    finite_cdf = truncated_cdf(finite_edges, k, lam)
    probabilities = np.diff(np.r_[finite_cdf, 1.0])
    return probabilities


def modal_class_probability(
    counts: np.ndarray, rng: np.random.Generator, repetitions: int
) -> tuple[int, float]:
    """Multinomial-bootstrap stability of the observed modal class."""
    modal_index = int(np.argmax(counts))
    probabilities = counts / counts.sum()
    resampled = rng.multinomial(int(counts.sum()), probabilities, size=repetitions)
    probability = float(np.mean(np.argmax(resampled, axis=1) == modal_index))
    return modal_index, probability


def shape_classification(ci_lower: float, ci_upper: float) -> str:
    if ci_upper < 1.0:
        return "monotonically_decreasing"
    if ci_lower > 1.0:
        return "right_skewed_unimodal"
    return "boundary_between_exponential_and_unimodal"


def fit_assessment(ks_p: float, ad_p: float) -> str:
    if ks_p >= 0.05 and ad_p >= 0.05:
        return "both_tests_acceptable"
    if ks_p < 0.05 and ad_p < 0.05:
        return "both_tests_indicate_lack_of_fit"
    return "tests_disagree"


def run_analysis(
    input_path: Path,
    output_directory: Path,
    seed: int,
    parameter_bootstrap: int,
    gof_bootstrap: int,
    mode_bootstrap: int,
) -> None:
    data = pd.read_csv(input_path, dtype={"tree_id": str})
    required = {"species", "census_year", "tree_id", "dbh_cm"}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    data["dbh_cm"] = pd.to_numeric(data["dbh_cm"], errors="raise")
    data["census_year"] = pd.to_numeric(data["census_year"], errors="raise").astype(int)
    if (data["dbh_cm"] < LOWER_TRUNCATION_CM).any():
        raise ValueError("Input contains DBH values below the 1-cm inclusion threshold")

    output_directory.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    results: list[dict[str, object]] = []
    bin_results: list[dict[str, object]] = []

    for species in SPECIES_ORDER:
        for year in YEAR_ORDER:
            group = data.loc[
                (data["species"] == species) & (data["census_year"] == year), "dbh_cm"
            ]
            x = group.to_numpy(dtype=float)
            if x.size == 0:
                continue

            k, lam, fitted_log_likelihood = fit_truncated_weibull(x)
            ci_lower, ci_upper = bootstrap_parameter_ci(x, rng, parameter_bootstrap)
            mode, skewness = truncated_mode_and_skewness(k, lam)
            ks_p, ad_p = parametric_gof_bootstrap(x, k, lam, rng, gof_bootstrap)
            lrt_p, delta_aic = model_comparison(x, fitted_log_likelihood)

            counts, _ = np.histogram(x, bins=BIN_EDGES)
            modal_index, modal_probability = modal_class_probability(counts, rng, mode_bootstrap)
            fitted_probabilities = fitted_bin_probabilities(k, lam)

            results.append(
                {
                    "species": species,
                    "census_year": year,
                    "n": x.size,
                    "mean_dbh_cm": np.mean(x),
                    "median_dbh_cm": np.median(x),
                    "shape_k": k,
                    "shape_k_ci_lower": ci_lower,
                    "shape_k_ci_upper": ci_upper,
                    "scale_lambda": lam,
                    "fitted_mode_cm": mode,
                    "fitted_skewness": skewness,
                    "ks_bootstrap_p": ks_p,
                    "ad_bootstrap_p": ad_p,
                    "fit_assessment": fit_assessment(ks_p, ad_p),
                    "lrt_p_k_equals_1": lrt_p,
                    "delta_aic_exponential_minus_weibull": delta_aic,
                    "shape_classification": shape_classification(ci_lower, ci_upper),
                    "observed_modal_class": BIN_LABELS[modal_index],
                    "modal_class_probability": modal_probability,
                }
            )

            observed_proportions = counts / counts.sum()
            for index, label in enumerate(BIN_LABELS):
                bin_results.append(
                    {
                        "species": species,
                        "census_year": year,
                        "dbh_class_cm": label,
                        "count": int(counts[index]),
                        "observed_proportion": observed_proportions[index],
                        "fitted_weibull_proportion": fitted_probabilities[index],
                        "observed_minus_fitted": observed_proportions[index]
                        - fitted_probabilities[index],
                        "is_observed_mode": index == modal_index,
                    }
                )

    pd.DataFrame(results).to_csv(
        output_directory / "weibull_results.csv", index=False, float_format="%.12g"
    )
    pd.DataFrame(bin_results).to_csv(
        output_directory / "dbh_class_model_comparison.csv", index=False, float_format="%.12g"
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("data/dbh_formal_analysis.csv"),
        help="CSV containing species, census_year, tree_id, and dbh_cm",
    )
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--seed", type=int, default=20261106)
    parser.add_argument("--parameter-bootstrap", type=int, default=2000)
    parser.add_argument("--gof-bootstrap", type=int, default=1000)
    parser.add_argument("--mode-bootstrap", type=int, default=5000)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    run_analysis(
        args.input,
        args.output,
        args.seed,
        args.parameter_bootstrap,
        args.gof_bootstrap,
        args.mode_bootstrap,
    )


if __name__ == "__main__":
    main()
