<img src="inst/nimbleDistance.png" align="right" width="150">

# nimbleDistance

**nimbleDistance** provides user-defined distributions for fitting Bayesian distance-sampling models in [nimble](https://r-nimble.org/). It includes half-normal and hazard-rate detection functions for line-transect and point-count surveys, with likelihoods for exact and binned distances.

Scalar likelihoods (`dHN`, `dHR`, `dHN_binned`, `dHR_binned`) are useful when detection parameters vary between observations. Vectorised likelihoods (`dHN_V`, `dHR_V`, `dHN_binned_V`, `dHR_binned_V`) are faster when a group of observations shares the same detection function.

The package is at an early stage of development. Suggestions and contributions are welcome.

## Installation

```r
remotes::install_github("scrogster/nimbleDistance")
```

If you wish to build the vignettes, then use the following code instead. Build time is around 20 minutes.

```r
remotes::install_github("scrogster/nimbleDistance", build_vignettes=TRUE)
```

## Minimal example

```r
library(nimbleDistance)

set.seed(7283)
true_distance <- runif(500, 0, 100)
detected <- rbinom(500, 1, exp(-true_distance^2 / (2 * 40^2)))
y <- true_distance[detected == 1]

code <- nimbleCode({
  y[1:n] ~ dHN_V(sigma, Xmax = 100, point = 0)
  sigma ~ dunif(1, 100)
})

samples <- nimbleMCMC(
  code = code,
  data = list(y = y),
  constants = list(n = length(y)),
  inits = list(sigma = 50),
  monitors = "sigma",
  niter = 2000,
  nburnin = 500
)

summary(samples)
```

See the package vignette for comparisons with maximum-likelihood fits from **Distance**, and the help pages for `dHN_binned` and `dHR_binned` for binned-data models.
