## Version 0.3.1

* Reject negative censoring rates and invalid simulation horizons instead of returning misleading data.
* Decode two-category multinomial draws directly in GenData.

## Version 0.3.0

* Use a shared Aalen–Johansen calculation for cumulative incidence, exact areas, and tie-aware standard errors and influence functions.
* Correct the two-sided permutation and bootstrap p-values. Add optional studentized permutation tests for AUC, AOC, and incidence at a fixed time.
* Use common stratum weights across arms. Check follow-up at the evaluation horizon and report undefined contrasts and resampling results.
* Return the earliest time at which cumulative incidence reaches a requested quantile probability. Correct the number at risk at and between observation times.
* Record and print the estimand, horizon or quantile probability, permutation method, and confidence-interval method in two-arm comparisons.
* Add regression tests for tied times, exact integration, follow-up and quantile boundaries, and two-arm inference.

## Version 0.2.3

* Reviewed code and added tests using Cursor.


## Version 0.2.2

* Moved CIC calculation into C++.
* Added testing.
* Added influence function calculation.
