# Pairwise trait diagnosability in R

`diagnose.R` implements the quantitative diagnosability criteria of Isler et al. (1998) for comparing populations or taxa.

## Input and use

Supply a data frame with one row per sample, a group column, and numeric trait columns. Use `NA` for missing or structurally absent measurements. Exclude identifiers and other metadata from `vars`.

```r
source("diagnose.R")
data <- read.csv("measurements.csv", na.strings = c("", "NA"))
results <- diagnose(data, group = "group", vars = c("duration", "frequency"))
results[which(results$diagnostic), ]
```

By default, the first column identifies groups and all remaining columns are treated as traits. `min.sample` defaults to 2 finite observations per group and trait and can be increased.

## Output

One row per unordered group pair and trait, with sample sizes (`n1`, `n2`), observed-range nonoverlap (`raw.nonoverlap`), and nonoverlap of mean ± t × SD limits (`t.nonoverlap`, using the 97.5th t percentile and group-specific n − 1 degrees of freedom). A trait is `diagnostic` only if both criteria pass. `NA` denotes insufficient data.

## Citation

If you use this script, please cite both:

- Isler, M. L., P. R. Isler, and B. M. Whitney (1998). Use of vocalizations to establish species limits in antbirds (Passeriformes: Thamnophilidae). *The Auk* 115:577–590. https://doi.org/10.2307/4089407
- Lima, R. D. (2026). Pairwise trait diagnosability in R. https://github.com/rafdlima/Isler_diagnosability_function.
