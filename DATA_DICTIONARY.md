# Data dictionary

Missing numeric values are represented by empty CSV fields. Proportions range
from 0 to 1 unless otherwise stated.

## `data/dbh_formal_analysis.csv`

Frozen input for the formal left-truncated Weibull analyses. It contains 8,272
valid DBH observations for the three species with adequate sample sizes.

| Column | Description |
|---|---|
| `species` | Scientific name. |
| `census_year` | Census year: 2017, 2019, 2021, 2023, or 2025. |
| `tree_id` | Persistent field identifier for an individual tree. Treated as text. |
| `dbh_cm` | Diameter at breast height in centimeters; all included values are at least 1 cm. |

## `data/live_tree_census_five_species.csv`

Individual-level records for 8,534 live stems of the five focal species across
five census years. A tree that survived across years has one record per census.

| Column | Description |
|---|---|
| `species` | Scientific name. |
| `census_period` | Original census month in `YYYY-MM` format. |
| `census_year` | Calendar year used in the analysis. |
| `tree_id` | Persistent field identifier for an individual tree. Treated as text. |
| `dbh_cm` | Diameter at breast height in centimeters; blank when no valid measurement was available. |
| `height_m` | Tree height in meters; blank when no valid measurement was available. |
| `vertical_layer` | `shrub` (<4 m), `subcanopy` (4 to <8 m), `canopy` (>=8 m), or `unclassified`. |

## `data/natural_regeneration_census.csv`

Individual-level records for 169 living naturally regenerated individuals
recorded in 2017, 2019, 2023, and 2025. Natural regeneration was defined as
woody individuals with DBH <1 cm.

| Column | Description |
|---|---|
| `species` | Scientific name. |
| `census_period` | Original census month in `YYYY-MM` format. |
| `census_year` | Calendar year used in the analysis. |
| `recruit_id` | Field identifier for a naturally regenerated individual. Treated as text. |
| `height_cm` | Plant height in centimeters. |
| `regeneration_layer` | `seedling` (height <=100 cm) or `sapling` (height >100 cm). |

## `data/seedling_root_trait_summary.csv`

Species-level summary statistics for the 2012 excavation of four naturally
regenerated seedlings per species. These summaries do not replace the missing
individual measurements and cannot reproduce the one-way ANOVA.

| Column | Description |
|---|---|
| `species` | Scientific name. |
| `n` | Number of excavated seedlings. |
| `root_length_mean_cm` | Mean root length in centimeters. |
| `root_length_se_cm` | Standard error of root length. |
| `stem_length_mean_cm` | Mean stem length in centimeters. |
| `stem_length_se_cm` | Standard error of stem length. |
| `root_to_stem_ratio_mean` | Mean individual root-length-to-stem-length ratio. |
| `root_to_stem_ratio_se` | Standard error of the individual ratios. |

## `reference/original_weibull_results.csv`

Archived model results from the original numerical-analysis workbook. Local
language labels are retained where present. The file is used by
`analysis/validate_outputs.py` to check deterministic estimates.

## `reference/original_dbh_class_comparison.csv`

Archived observed and Weibull-fitted proportions for the seven DBH classes in
the original numerical-analysis workbook.

## Generated files in `outputs`

### `population_vertical_summary.csv`

Live-stem counts and proportions by species, census year, and vertical layer.

### `natural_regeneration_summary.csv`

Natural-regeneration counts, annual contributions, and seedling/sapling
proportions by species and census year.

### `dbh_class_summary_five_species.csv`

Observed counts and proportions in seven DBH classes (`1-<5`, `5-<10`,
`10-<15`, `15-<20`, `20-<25`, `25-<30`, and `>=30` cm) for all five focal
species.

### `weibull_results.csv`

Maximum-likelihood estimates, bootstrap intervals and P values, model
comparisons, distribution classifications, and modal-class stability for the
three formally modeled species.

### `dbh_class_model_comparison.csv`

Observed and fitted proportions for the seven DBH classes for each modeled
species and census year.

