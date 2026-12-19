# Supplementary code: empirical application (DBE-KT22)

This code reproduces the empirical application in Section 5 of the article. It builds the analysed data from the DBE-KT22 files. It fits the DINA and the R-DINA model with the R package manyCDM. It fits the DINA model by stochastic EM (StEM) for comparison, also with manyCDM.

## Files

| File | What it does |
|:--|:--|
| `01_prepare_data.R` | Builds the responses Y (774 x 205) and the Q-matrix Q (205 x 58) from the DBE-KT22 csv files in five steps: first attempt and scoring; item-by-KC matrix with 93 knowledge components (KCs); 28 merges; 7 deletions of a KC with its one item; removal of students with more than half of the items missing. Writes `Y.csv`, `Q.csv`, `attributes.csv` (names of the 58 attributes and the KCs merged into them) and `deleted_items.csv`. Base R only. |
| `rules/merge_rules.csv` | The 28 merges: source KC, target KC and the stated reason. |
| `rules/delete_rules.csv` | The 7 deleted KCs and the stated reason. |
| `rules/student_filter_rule.csv` | The student filter (more than 50% of the items missing). |
| `02_fit_manyCDM.R` | Fits the DINA and the R-DINA model by joint maximum likelihood with graph-based classification (`fit_cdm()`, package defaults). Reports the attribute graph (`elimination_order()`) and the accuracy index (`cdm_accuracy()`). Writes, for each model, the classifications (`alpha_*.csv`), the mastery probabilities (`prob_*.csv`), the item parameters (`items_*.csv`) and a table by attribute (`attributes_*.csv`), plus both fits (`fits_manyCDM.rds`). |
| `03_fit_stem.R` | Fits the DINA model by StEM with `fit_stem()` of manyCDM and its default settings, seed 1. Writes the classifications (`alpha_stem.csv`), the posterior means of the attributes (`prob_stem.csv`), the item parameters (`items_stem.csv`) and the fit (`fit_stem.rds`). |
| `manyCDM_0.3.1.tar.gz` | Source package of manyCDM 0.3.1. `fit_cdm()` is the method of the article. `fit_stem()` is the StEM algorithm of W. Ma, Wang and Xu (2026), adapted from the package HighDimenCDM 0.1.0 to the DINA and R-DINA models and to missing responses. |
| `manyCDM/` | The same source package, unpacked for reading. |

Each script also writes a log of its output (`*_log.txt`) to the output folder.

## Software

- R 4.5.1 on Windows 11 (x64).
- manyCDM 0.3.1 (included), which needs Rcpp and coda from CRAN. It has compiled code, so it is installed from source with a C++ toolchain: `install.packages("manyCDM_0.3.1.tar.gz", repos = NULL, type = "source")`. We used Rtools 4.5 (GCC 14.2.0).

## Data

The DBE-KT22 data (Abdelrahman et al., 2022) are available from the Australian Data Archive: https://doi.org/10.26193/6DZWOH. The data are not included here. Download the csv archive (`2_DBE_KT22_datafiles_100102_csv.zip`) and unzip it. `01_prepare_data.R` reads `Transaction.csv`, `Question_KC_Relationships.csv` and `KCs.csv`.

## How to run

Set the working directory to this folder. Then run the three scripts in order:

```
Rscript 01_prepare_data.R path/to/DBE-KT22/csv output
Rscript 02_fit_manyCDM.R output
Rscript 03_fit_stem.R output
```

The first argument of `01_prepare_data.R` is the folder with the csv files. The last argument of each script is the output folder (default `output`). `02` and `03` read `Y.csv` and `Q.csv` from it.

Run times on our computer: `01` 1 s; `02` 2 s (DINA 1.7 s, R-DINA 0.2 s); `03` 29 s. The fit times vary between runs.

## Expected results

| Quantity | This code | Article |
|:--|:--|:--|
| Raw data (`Transaction.csv`) | 161,953 attempts by 1,264 students on 212 questions | |
| Respondents, items, attributes | 774, 205, 58 | 774, 205, 58 |
| Items requiring 1, 2, 3, 4 attributes | 83, 85, 30, 7 | 83 one, 122 two to four |
| Items answered per respondent (median) | 179 | 179 |
| Missing responses | 14.6% (23,202 of 158,670) | 14.6% |
| Pairs of attributes required together by an item | 84 of 1,653 | 84 of 1,653 |
| Parts of the attribute graph | 13: 41, 4, 3 and ten single attributes | 13: 41, 4, 3 and ten |
| Width; table entries | 5; 574 | 5; 574 |
| Parts classified by attribute elimination | all | all |
| Respondent-attribute pairs without classification | 4,330 of 44,892 (9.6%) | 9.6% |
| Classified pairs | 40,562 | 40,562 |
| Proportion mastered: DINA, R-DINA, StEM | .715, .893, .631 | .71, .89, .63 |
| Accuracy index, DINA (mean over attributes; range) | .852; .66 to .98 | .85; .66 to .98 |
| Mean guessing, mean slipping: DINA | .534, .093 | .53, .09 |
| Mean guessing, mean slipping: StEM | .624, .082 | .62, .08 |
| DINA: iterations; log-likelihood | 23; -41,766.1 | |
| R-DINA: error rate; accuracy index | .175; .884 | |

The proportion mastered under StEM is over the 40,562 classified pairs. Over all pairs it is .619.

## Verification

We ran the three scripts in order on 2026-12-07 and compared the output with the stored results of the article.

- **Data.** Y and Q are identical to the analysed data of the article (R `identical()`, with names and order).
- **manyCDM.** Both fits are identical in every component to the stored fits, which were made with the same code under its development name (fastCDM 0.2.1), with manyCDM 0.3.0. This covers the classifications, mastery probabilities, item parameters, separated attributes, margins, log-likelihood, iterations, widths and table entries. The written csv files are byte-identical. Only the run time differs.
- **StEM.** `fit_stem()` reproduces the stored fit of seed 1, which was made with the same StEM code outside the package. The written csv files are byte-identical.
- **Version 0.3.1.** manyCDM 0.3.1 renames one function: `cdm_reliability()` is now `cdm_accuracy()`. We ran the three scripts again on 2026-12-18 with manyCDM 0.3.1. All written csv files are byte-identical to those of 2026-12-07.

## Licence

manyCDM is licensed under GPL-3. Its `fit_stem()` is adapted from HighDimenCDM 0.1.0 (CRAN), which is licensed under GPL-3.

## References

Abdelrahman, G., Abdelfattah, S., Wang, Q., & Lin, Y. (2022). *DBE-KT22: A knowledge tracing dataset based on online student evaluation*. arXiv. https://arxiv.org/abs/2208.12651

Mei, Y., Ma, W., Wang, K., & Xu, G. (2026). *HighDimenCDM: Stochastic EM algorithm for high-dimensional cognitive diagnosis* (R package version 0.1.0). CRAN.

Ma, W., Wang, K., & Xu, G. (2026). A stochastic expectation-maximization algorithm for high dimensional cognitive diagnosis models. *Behaviormetrika*. Advance online publication. https://doi.org/10.1007/s41237-026-00311-x
