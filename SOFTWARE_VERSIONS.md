# Software versions

## Original analysis environment reported in the manuscript

- Python 3.12.14
- NumPy 2.3.5
- pandas 2.2.3
- SciPy 1.17.0

## Repository verification environment

The repository was assembled and successfully rerun with:

- Python 3.12.16
- NumPy 2.3.5
- pandas 2.2.3
- SciPy 1.17.0

The three Python packages are pinned in `requirements.txt`. Python patch
versions 3.12.14 and 3.12.16 produced matching deterministic estimates in the
verification performed for this archive.

## Random-number generation

Bootstrap analyses use NumPy's `default_rng` with seed `20261106`. The following
resampling settings are used by default:

- Weibull shape-parameter confidence interval: 2,000 nonparametric resamples;
- Kolmogorov–Smirnov and Anderson–Darling goodness-of-fit tests: 1,000
  parametric bootstrap samples with model refitting; and
- observed DBH modal-class stability: 5,000 multinomial resamples.

