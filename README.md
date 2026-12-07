# SunClock and SunClock-CP

SunClock and SunClock-CP are open, individual-level DNA methylation age estimators trained in 904 healthy THPA adults aged 20–50 years. The repository contains the finalized model coefficients and a base R scoring function.

| Model | Input platform | Model CpGs |
| --- | --- | ---: |
| SunClock | Whole-genome bisulfite sequencing (WGBS) | 6,574 |
| SunClock-CP | Illumina 450K, EPICv1, EPICv2, and MSA arrays | 1,737 |

## Quick start

Clone or download this repository and run the demo from its root with R 4.0 or later.

```sh
git clone https://github.com/HumanPhenomics/SunClock.git
cd SunClock
Rscript demo.R
```

`demo_methylation.csv` contains five fully synthetic samples, with CpGs in rows and samples in columns. The values are beta-distributed draws centered around aggregate THPA reference betas, with sample-level shifts and 3–7 simulated missing values per sample.

```text
  Sample_ID  DNAmAge Observed_CpG_Count Missing_CpG_Count
 Synthetic1 23.16331               1734                 3
 Synthetic2 29.93255               1732                 5
 Synthetic3 33.37982               1733                 4
 Synthetic4 41.02029               1730                 7
 Synthetic5 47.12500               1731                 6
```

## Input and parameters

Supply a sample-by-CpG numeric matrix or data frame. Use unique sample IDs as row names and unique CpG identifiers as column names. Beta values range from 0 to 1, with `NA` for missing values. Use `check.names = FALSE` when reading CSV files to preserve the identifiers.

- For SunClock-CP, use the Illumina IDs in the `CpG_name` column of `SunClock-CP_coef.csv`, such as `cg00034076`.
- For SunClock, use the genomic interval strings in `SunClock_coef.csv`, such as `chr12:21771411:21771412` for hg38. Match `CpG_pos` for hg38 or `CpG_pos_hg19` for hg19. The hg19 column contains 5,625 mappings carried forward from the previous coefficient table. The other 949 model sites count as missing for hg19 input.

| Parameter | Default | Description |
| --- | --- | --- |
| `beta_matrix` | Required | Numeric matrix or data frame with samples in rows and CpGs in columns. |
| `model_type` | `"array"` | Use `"array"` for SunClock-CP or `"WGBS"` for SunClock. |
| `genome_version` | `"hg38"` | Use `"hg38"` or `"hg19"` for WGBS coordinate matching. Array scoring uses probe IDs. |
| `coef_dir` | `"."` | Repository root or another directory containing the coefficient CSVs and the `reference/` subdirectory. |
| `compute_accel` | `FALSE` | Set to `TRUE` to fit age acceleration within the submitted cohort. |
| `pheno_df` | `NULL` | Optional metadata data frame with unique `Sample_ID` values matching the input row names. Age acceleration requires an `Age` column containing chronological ages in years. |
| `impute` | `"reference"` | Missing-CpG strategy. Options are `"reference"`, `"cohort"`, and `"zero"`. The WGBS default uses zero. |

## Missing-CpG handling

Both absent CpG columns and `NA` cells count as missing. The score is the stored intercept plus the weighted sum of the observed and filled beta values.

| `impute` | SunClock-CP | SunClock (WGBS) |
| --- | --- | --- |
| `"reference"` | Fills each missing beta with the per-site mean from the THPA 20–60-year reference cohort. A sample's prediction is independent of other submitted samples. | Uses zero. Explicitly requesting `"reference"` issues a warning. |
| `"cohort"` | Uses the mean of observed values at each site in the submitted cohort. Sites with no observations use the THPA reference mean. | Uses the mean of observed values at each site in the submitted cohort. Sites with no observations use zero. |
| `"zero"` | Fills missing betas with zero. | Fills missing betas with zero. |

The array reference table is [THPA_reference_beta_SunClock-CP.tsv](reference/THPA_reference_beta_SunClock-CP.tsv). If the table is missing, array `"reference"` and `"cohort"` modes issue a warning and use zero as the fallback. With the reference table available, these two modes return `NA` for samples with zero observed model CpGs.

## R examples

Run these examples in order from the repository root.

### SunClock-CP array prediction

```r
source("SunClock_script.R")
array_betas <- t(read.csv("demo_methylation.csv", row.names = 1, check.names = FALSE))
predict_epigenetic_age(array_betas, model_type = "array")
```

### SunClock WGBS prediction

This example uses two synthetic measurements to demonstrate hg38 coordinate matching. Supply your WGBS beta matrix for sample scoring.

```r
wgbs_coefs <- read.csv("SunClock_coef.csv")
hg38_ids <- head(wgbs_coefs$CpG_pos[wgbs_coefs$CpG_pos != "(Intercept)"], 2)
wgbs_betas <- matrix(c(0.42, 0.76), nrow = 1,
                     dimnames = list("SyntheticWGBS", hg38_ids))
predict_epigenetic_age(wgbs_betas, model_type = "WGBS", genome_version = "hg38")
```

### Age acceleration with sample metadata

```r
pheno <- data.frame(
  Sample_ID = rownames(array_betas),
  Age = c(24, 29, 35, 40, 46),
  Group = c("A", "A", "B", "B", "B")
)
predict_epigenetic_age(array_betas, compute_accel = TRUE, pheno_df = pheno)
```

## Output

| Column | Description |
| --- | --- |
| `Sample_ID` | Input sample identifier, in input row order. |
| `DNAmAge` | Predicted DNA methylation age in years. |
| `DNAm_age_accel` | Residual in years from regressing predicted age on chronological age in the submitted cohort. Returned when `compute_accel = TRUE`. Requires at least three scored samples and at least two distinct chronological ages. |
| `Observed_CpG_Count` | Number of model CpGs measured for the sample before imputation. |
| `Missing_CpG_Count` | Number of absent or missing model CpGs for the sample before imputation. |
| Phenotype columns | Additional columns from `pheno_df`, aligned by `Sample_ID`. |

## Contact

Yuxin Sun ([sunyuxin2022@sinh.ac.cn](mailto:sunyuxin2022@sinh.ac.cn))

## License

Released under the [MIT License](LICENSE).
