# Duona landslide tree population analyses

This repository contains the data and Python code used to analyze diameter at
breast height (DBH), vertical forest structure, and natural regeneration of five
shade-intolerant tree species at the Duona landslide site in southern Taiwan.
The monitoring data span 2017–2025. The repository accompanies the manuscript
**“Seedling root extension and eight-year population dynamics of five
shade-intolerant trees at the Duona landslide site.”**

## Study species

- *Trema orientalis*
- *Mallotus paniculatus* var. *paniculatus*
- *Rhus chinensis* var. *roxburghii*
- *Hibiscus taiwanensis*
- *Litsea cubeba*

## Repository contents

```text
.
├── analysis/
│   ├── population_summaries.py
│   ├── validate_outputs.py
│   └── weibull_dbh_analysis.py
├── data/
│   ├── dbh_formal_analysis.csv
│   ├── live_tree_census_five_species.csv
│   ├── natural_regeneration_census.csv
│   └── seedling_root_trait_summary.csv
├── outputs/
│   ├── dbh_class_model_comparison.csv
│   ├── dbh_class_summary_five_species.csv
│   ├── natural_regeneration_summary.csv
│   ├── population_vertical_summary.csv
│   └── weibull_results.csv
├── reference/
│   ├── original_dbh_class_comparison.csv
│   └── original_weibull_results.csv
├── DATA_AUDIT.md
├── DATA_DICTIONARY.md
├── OPEN_RESEARCH_STATEMENT.txt
├── SOFTWARE_VERSIONS.md
├── requirements.txt
└── run_all.py
```

The `data` directory contains analysis-ready records. The `reference` directory
contains the numerical results archived from the original analysis workbook and
is used only to verify deterministic model estimates. The `outputs` directory
contains results produced by the included scripts.

## Reproducing the analyses

Python 3.12 is recommended. From the repository root, create an isolated
environment and install the pinned dependencies:

```bash
python -m venv .venv
```

On Linux or macOS:

```bash
source .venv/bin/activate
```

On Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

Then install the dependencies and run all analyses:

```bash
python -m pip install -r requirements.txt
python run_all.py
```

The full run performs the following operations:

1. summarizes live stems, vertical layers, DBH classes, and natural regeneration;
2. fits left-truncated Weibull distributions to DBH measurements for the three
   species with adequate sample sizes;
3. generates bootstrap confidence intervals, goodness-of-fit assessments, and
   modal-class stability estimates; and
4. checks deterministic Weibull results against the archived original results.

The default bootstrap settings reproduce those described in the manuscript:
2,000 nonparametric resamples for the Weibull shape-parameter confidence
interval, 1,000 parametric bootstrap samples for goodness-of-fit tests, and
5,000 multinomial bootstrap samples for modal-class stability. The random seed
is `20261106`.

Bootstrap results can differ slightly from values generated in an earlier
interactive run if the order of random-number consumption differs. Maximum
likelihood estimates, likelihood-ratio tests, AIC comparisons, fitted modes,
and fitted skewness are deterministic and are checked by
`analysis/validate_outputs.py`.

## Statistical model

For *T. orientalis*, *M. paniculatus* var. *paniculatus*, and *R. chinensis*
var. *roxburghii*, a two-parameter Weibull distribution was fitted separately
for each census year. Because trees entered the DBH census at 1 cm, the model
was conditioned on DBH being at least 1 cm. Shape (`k`) and scale (`lambda`)
parameters were estimated by maximum likelihood.

- `k < 1`: monotonically decreasing density from the inclusion threshold;
- `k = 1`: left-truncated exponential distribution; and
- `k > 1`: unimodal distribution.

The fitted shape was classified using the 95% bootstrap confidence interval for
`k`. Model adequacy was assessed with parametric-bootstrap Kolmogorov–Smirnov
and Anderson–Darling tests after refitting each simulated sample. A
likelihood-ratio test and AIC compared the fitted Weibull model with the
restricted `k = 1` model.

For *H. taiwanensis* and *L. cubeba*, late-census sample sizes were too small for
formal distribution fitting; their DBH-class structures are summarized
descriptively.

## Important data limitations

The repository contains species-level means and standard errors for the 2012
seedling root excavation study. The 20 individual seedling measurements were
not present in the available project files when this archive was assembled.
Consequently, the one-way ANOVA of root-to-stem length ratios cannot be rerun
from this repository until those individual records are added. No individual
root measurements were inferred or reconstructed from summary statistics.

One additional cross-file inconsistency identified during quality control is
described in `DATA_AUDIT.md`. The frozen DBH file used for the formal Weibull
analysis was retained unchanged so that the published analysis remains exactly
reproducible.

## Data sensitivity and identifiers

The study concerns common tree species and contains no human-subject data. Tree
and recruit identifiers are plot-level research identifiers. The repository
does not provide coordinates for individual plants.

## Contact

An-Ching Chung  
Lioukuei Research Center, Taiwan Forestry Research Institute, Ministry of
Agriculture, Taiwan  
Email: cac335@tfri.gov.tw

## License

No reuse license has been assigned in this prepared archive. Before public
release, the corresponding author should select an appropriate code and data
license in accordance with institutional and journal requirements.

