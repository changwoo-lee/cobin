# cobin 1.0.1.8

* Fixes false convergence in `glm.cobin()` with the probit link. The
  default fitter retries unstable interior fits and rejects numerical
  saturation. It also detects separation at zero or one for all five
  built-in links, accounting for positive observation weights.
* Adds optional hybrid micobin density evaluation above order 70 for
  `dmicobin()`, `micobinreg()` and `spmicobinreg()`. Exact remains the default.
* Reports omitted mixture probability when the micobin cutoff is too low.

# cobin 1.0.1.7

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
