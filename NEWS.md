# cobin 1.0.1.4

## Unreleased fixes

* Fixes an incorrectly indexed adaptive proposal covariance in spatial cobin
  and micobin regression, for both full GP and NNGP models and for fixed or
  estimated spatial decay. A shared centered online update now uses the sample
  covariance of the accumulated transformed parameter states, plus the existing
  diagonal regularization. This prevents negative proposal variances caused by
  the old recurrence when adaptation starts at iteration 100.
