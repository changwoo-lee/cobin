# cobin 1.0.1.6

* Uses stable spline CDFs in `pcobin()` and `pmicobin()`, replacing numerical
  integration and the large-lambda normal approximation. Adds `pIH()`.

# cobin 1.0.1.5

* Fixes adaptive covariance updates that could crash spatial cobin and
  micobin samplers when adaptation starts.
