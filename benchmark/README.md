# Recompute Table II

Run `python verify_table_ii.py` from the repository root after installing the [Python dependencies](../requirements.txt). The script calculates all four columns for the nine methods in the paper. It runs offline.

[table_ii.csv](table_ii.csv) contains the matched predictions and references used in Table II and the scatterplots in Fig. 4. The study sampled 30 pixels at the Halagou Coal Mine, China, in 2019–2021. Each of the 970 rows is one eligible 30 m pixel in one calendar month. All methods use the same rows. The demonstration pixel in [examples/public_pixel](../examples/public_pixel/) is a separate example.

| Column | Meaning |
| --- | --- |
| `pixel_id` | Study pixel identifier shared across months |
| `year`, `month` | Withheld calendar year and month, with months numbered 1–12 |
| `reference` | Median of daily Sentinel-2 NDVI medians on at least two valid dates in that month |
| `LBR-Fuse`, `WM`, `LI`, `SG`, `WH`, `FPH`, `TSIRF-SWA`, `STMS`, `SSLI` | Monthly NDVI estimates for the methods defined in Table I, in Table II order |

The reconstruction excludes observations in the target month. No additional observations were randomly removed for this table. NDVI is dimensionless. Each matched record has equal weight. For error = estimate − reference, RMSE is the square root of the mean squared error, MAE is the mean absolute error, Bias is the mean signed error, and CORR is the Pearson correlation of estimates with references. Round only the final metrics to four decimal places.

The script recomputes the scores from saved predictions. Regenerating all nine sets of predictions from satellite scenes would also require the original sampling and baseline pipelines. The additional-removal experiment in Fig. 8 uses a different averaging scheme. Its mean RMSE gives equal weight to eligible year–month combinations.

The authors derived these records from the study experiments. Contains modified Copernicus Sentinel data (2019–2021). Landsat data courtesy of the U.S. Geological Survey. See the article for the input products and baseline references.
