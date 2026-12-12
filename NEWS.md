# cobin (development version)

* Fixes Student-t coefficient priors in fixed-effect samplers.
* Preserves supplied spatial `lambda_logprior` and `lambda_max` settings.
* Fixes GLM weights, offsets, response handling, links, and simulation.
* Corrects sampler priors, saved likelihoods, lambda handling, and MH adaptation.
* Stabilizes near-zero means, random generation, and micobin boundary weights.
* Rejects unsupported Bayesian formula offsets and adds regression tests.

# cobin 1.0.1.6

* Uses stable spline CDFs in `pcobin()` and `pmicobin()`, replacing numerical
  integration and the large-lambda normal approximation. Adds `pIH()`.

# cobin 1.0.1.5

* Fixes adaptive covariance updates that could crash spatial cobin and
  micobin samplers when adaptation starts.
