#' Half-normal distribution for use in \code{nimble} models
#'
#' \code{dHN} and \code{dHN_V} provide half-normal detection
#' distributions that can be used directly from R or in \code{nimble}
#' models. The corresponding randomisation routines \code{rHN} and \code{rHN_V}
#' generate random distances from the corresponding distance-detection distribution
#' using exact inverse transform sampling.
#' Distances outside \code{[0, Xmax]} have zero density.
#'
#' @aliases dHN dHN_V rHN rHN_V
#'
#' @name dHN
#' @param x distance observations. Either a single value (dHN) or a vector of values (dHN_V)
#' @param sigma scale of the half-normal distribution
#' @param Xmax right truncation distance for integration of the likelihood function
#' @param point integer/logical, if 1 compute likelihood for point transects, if 0 (default) compute likelihood for line transects
#' @param log integer/logical, if 1 (TRUE), return the log-likelihood
#' @param n number of random values to generate
#'
#' @author Michael Scroggie
#'
#' @keywords half-normal distance sampling
#' @examples
#'
#' library(nimble)
#'
#' # Direct invocation of functions from R to evaluate the likelihood
#' dHN(x = 20, sigma = 40, Xmax = 100)
#' dHN(x = 20, sigma = 40, Xmax = 100, point = 1)
#'
#' set.seed(7283)
#' N <- 1000
#' true_y <- runif(N, 0, 100)
#' sigma_true <- 40
#'
#' # Half-normal detection
#' p_detect <- exp(-true_y^2 / (2 * sigma_true^2))
#' plot(p_detect ~ true_y, type = "p")
#' detect <- rbinom(N, 1, p_detect)
#'
#' # Observations
#' y <- true_y[detect == 1]
#' nind <- length(y)
#' hist(y, breaks = 20)
#'
#' distCodeV <- nimbleCode({
#'   y[1:nind] ~ dHN_V(sigma, 100, point = 0)
#'   sigma ~ dunif(10, 70)
#' })
#'
#' # Inits and monitors
#' inits <- function() list(sigma = 50)
#' params <- c("sigma")
#'
#' # Generate MCMC samples (passing y as data, not constants)
#' samples <- nimbleMCMC(
#'   code = distCodeV,
#'   data = list(y = y),
#'   constants = list(nind = nind),
#'   inits = inits,
#'   monitors = params,
#'   niter = 2000,
#'   nburnin = 1000
#' )
#'
#' layout(matrix(1:2, nrow = 2))
#' hist(y, freq = FALSE)
#' x_grid <- 1:100
#' sigma_est <- mean(samples[, "sigma"])
#' lines(x = x_grid, y = sapply(x_grid, dHN, sigma = sigma_est), col = "red")
#' hist(samples[, "sigma"], col = "red")
#'
#' @rdname dHN
#' @export
dHN <- nimbleFunction(
	run = function(x = double(0),
								 sigma = double(0),
								 Xmax = double(0, default = 100),
								 point = integer(0, default = 0),
								 log = integer(0, default = 0)) {
		returnType(double(0))
		if(x < 0 | x > Xmax) {
			if(log) return(-Inf) else return(0)
		}

		inv_2sigma2 <- 1.0 / (2.0 * sigma * sigma)

		if (point == 0) {
			log_int <- log(2.0 * (pnorm(Xmax, 0.0, sigma) - 0.5) * sigma) + 0.5 * log(pi / 2.0)
			LL <- -x * x * inv_2sigma2 - log_int
		} else {
			log_int <- 2.0 * log(sigma) + log(1.0 - exp(-Xmax * Xmax * inv_2sigma2))
			LL <- log(x) - x * x * inv_2sigma2 - log_int
		}

		if (log) return(LL) else return(exp(LL))
	}
)

#' @rdname dHN
#' @export
rHN <- nimbleFunction(
	run = function(n = integer(),
								 sigma = double(0),
								 Xmax = double(0, default = 100),
								 point = integer(0, default = 0)) {
		returnType(double(0))

		u <- runif(1, 0.0, 1.0)

		if (point == 0) {
			p_max <- pnorm(Xmax, 0.0, sigma)
			u_trunc <- 0.5 + u * (p_max - 0.5)
			return(qnorm(u_trunc, 0.0, sigma))
		} else {
			c_max <- 1.0 - exp(-Xmax * Xmax / (2.0 * sigma * sigma))
			return(sigma * sqrt(-2.0 * log(1.0 - u * c_max)))
		}
	}
)

#' @rdname dHN
#' @export
dHN_V <- nimbleFunction(
	run = function(x = double(1),
								 sigma = double(0),
								 Xmax = double(0, default = 100),
								 point = integer(0, default = 0),
								 log = integer(0, default = 0)) {
		returnType(double(0))
		if(min(x) < 0 | max(x) > Xmax) {
			if(log) return(-Inf) else return(0)
		}

		n <- length(x)
		inv_2sigma2 <- 1.0 / (2.0 * sigma * sigma)
		sum_x2 <- sum(x * x)

		if (point == 0) {
			log_int <- log(2.0 * (pnorm(Xmax, 0.0, sigma) - 0.5) * sigma) + 0.5 * log(pi / 2.0)
			LL <- -sum_x2 * inv_2sigma2 - n * log_int
		} else {
			log_int <- 2.0 * log(sigma) + log(1.0 - exp(-Xmax * Xmax * inv_2sigma2))
			LL <- sum(log(x)) - sum_x2 * inv_2sigma2 - n * log_int
		}

		if (log) return(LL) else return(exp(LL))
	}
)

#' @rdname dHN
#' @export
rHN_V <- nimbleFunction(
	run = function(n = integer(),
								 sigma = double(0),
								 Xmax = double(0, default = 100),
								 point = integer(0, default = 0)) {
		returnType(double(1))

		u <- runif(n, 0.0, 1.0)

		if (point == 0) {
			p_max <- pnorm(Xmax, 0.0, sigma)
			u_trunc <- 0.5 + u * (p_max - 0.5)
			return(qnorm(u_trunc, 0.0, sigma))
		} else {
			c_max <- 1.0 - exp(-Xmax * Xmax / (2.0 * sigma * sigma))
			return(sigma * sqrt(-2.0 * log(1.0 - u * c_max)))
		}
	}
)

