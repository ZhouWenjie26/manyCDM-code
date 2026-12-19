# manyCDM 0.3.1

* `cdm_reliability()` is renamed `cdm_accuracy()`, and the class of its result is
  `cdm_accuracy`. The function returns the accuracy and the consistency of the
  classifications as before. No computation changes.

# manyCDM 0.3.0

* New function `fit_stem()` fits the DINA and the R-DINA model by the
  stochastic EM (StEM) algorithm of Ma, Wang and Xu (2026). The code is
  adapted from the package HighDimenCDM 0.1.0 (Mei, Ma, Wang and Xu) to the
  DINA and R-DINA models and to missing responses. Under the DINA model it
  gives the same results as our earlier re-implementation `stem_ma2026` with
  the same seed. The R-DINA version is new: one error rate for all items,
  estimated in the M-step from the mismatches pooled over the items.
* The licence is now GPL-3, because `fit_stem()` is adapted from GPL-3 code
  (HighDimenCDM). Versions up to 0.2.1 were MIT.
* New dependency: coda (Geweke diagnostic of the burn-in rule).
* `fit_cdm()`, `elimination_order()`, `cdm_reliability()` and `cdm_itemfit()`
  are unchanged. One fix in the help of `fit_cdm()`: the description of `Q`
  was shown as a numbered list.

# manyCDM 0.2.1

* fastCDM 0.2.1 under its final name. Code and defaults are unchanged.
