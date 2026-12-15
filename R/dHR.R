#' Hazard rate distribution for use in \code{nimble} models
#'
#' \code{dHR} and \code{dHR_V} provide hazard-rate detection
#' distributions that can be used directly from R or in \code{nimble}
#' models. The corresponding randomisation routines \code{rHR} and \code{rHR_V} generate random distances
#' from the corresponding hazard-rate distribution.
#' \code{integralHR} is a helper function for computing the integral for the hazard-rate function with the specified parameters.
#' Distances outside \code{[0, Xmax]} have zero density.
#'
#' @aliases dHR dHR_V rHR rHR_V
#'
#' @name dHR
#' @param x distance data. either a single value (dHR) or a vector of values (dHR_V)
#' @param b shape of the hazard rate function
#' @param sigma scale of the hazard rate function
#' @param Xmax right truncation distance for integration of the likelihood function
#' @param point logical value indicating that point surveys were used rather than line-transects. Defaults to zero.
#' @param log if TRUE, return the log-likelihood
#' @param n   number of random values to generate
#'
#' @author Michael Scroggie
#'
#' @keywords hazard rate
#' @examples
#'
#' #direct invocation of functions from R to evaluate the likelihood
#' dHR(x=20, b=1, sigma=40, Xmax=100)
#' dHR(x=20, b=1, sigma=40, Xmax=100, point=1)
#'
#'set.seed(8836)
#'N=500
#'true_y<-runif(N, 0, 100)
#'#hazard rate truth
#'sigma_true<-40
#'b_true<- 5
#'#detection
#'p_detect<- 1-exp(-(true_y/sigma_true)^(-b_true))
#'plot(p_detect~true_y, type="p")
#'detect<-rbinom(N, 1, p_detect)
#'#observations
#'y<-true_y[detect==1]
#'rug(y, side=1)
#'nind<-length(y)
#'hist(y, breaks=20)
#'	distCodeV<-nimbleCode({
#'  y[1:nind]~dHR_V(b, sigma, 100, point=0)
#'  sigma~dunif(10, 70)
#'  b~dunif(2, 20)
#'  p_mean<-RintegralHR(b, sigma, 0, 100, point=0)/100
#'  })
#'#inits and monitors
#'inits <- function() list(sigma=50, b=5)
#'params <- c("sigma", "b", "p_mean")
#'
#'#generate some MCMC samples
#'samples <- nimbleMCMC(
#'	code = distCodeV,
#'	constants = list(nind=nind), ## the distance data
#'	data=list(y=y),
#'	inits = inits,
#'	monitors = params,
#'	niter = 2000,
#'	nburnin = 500)
#'
#'hist(samples[,"sigma"], col="red", xlab="sigma")
#'abline(v=sigma_true, col="blue", lwd=2)
#'hist(samples[,"b"], col="red", xlab="b")
#'abline(v=b_true, col="blue", lwd=2)


#' @rdname dHR
#' @export
dHR <- nimbleFunction(
	run = function(x = double(0),
								 b = double(0),
								 sigma = double(0),
								 Xmax = double(0, default=100),
								 point = integer(0, default = 0),
								 log = integer(0, default = 0)) {
		returnType(double(0))
		if(x < 0 | x > Xmax) {
			if(log) return(-Inf) else return(0)
		}
		integral <- HR_cumint(Xmax, b, sigma, point)
		# log g(x) = log(1 - exp(-h)), with h = (x/sigma)^(-b). For small h,
		# 1 - exp(-h) loses precision and eventually rounds to zero, so use
		# log(h) - h/2 + h^2/24 instead.
		log_h <- -b * log(x / sigma)
		h <- exp(log_h)
		if(h < 1e-4) {
			log_p <- log_h - h / 2 + h * h / 24
		} else {
			log_p <- log(1 - exp(-h))
		}
		if(point == 1) log_p <- log_p + log(x)
		LL <- log_p - log(integral)
		if(log) return(LL)
		return(exp(LL))
	},
	buildDerivs = FALSE
)

#' @rdname dHR
#' @export
rHR<- nimbleFunction(
	run = function(n = integer(),
								 b = double(0),
								 sigma = double(0),
								 Xmax  = double(0, default=100),
								 point = integer(0, default = 0)) {
		returnType(double(0))
		k<-0
		while(k==0){
			if(point == 0) {
				xrand <- runif(1, 0, Xmax)
			} else {
				# Radial distance of a uniform point in a disk
				xrand <- Xmax * sqrt(runif(1, 0, 1))
			}
			p <- 1-exp(-(xrand/sigma)^(-b))
			k=rbinom(1, 1, p)
		}
		return(xrand)
	}
)

#########################################################################################
#vectorized versions of dHR computes likelihood for a set of distances with common parameters
# much faster
#' @rdname dHR
#' @export
dHR_V <- nimbleFunction(
	run = function(x = double(1),
								 b = double(0),
								 sigma = double(0),
								 Xmax = double(0, default = 100),
								 point = integer(0, default = 0),
								 log = integer(0, default = 0)) {
		returnType(double(0))
		if(min(x) < 0 | max(x) > Xmax) {
			if(log) return(-Inf) else return(0)
		}
		integral <- HR_cumint(Xmax, b, sigma, point)
		# Sum log g(x) with the same small-h series used by dHR
		n <- length(x)
		sum_log_p <- 0
		for(i in 1:n) {
			log_h <- -b * log(x[i] / sigma)
			h <- exp(log_h)
			if(h < 1e-4) {
				sum_log_p <- sum_log_p + log_h - h / 2 + h * h / 24
			} else {
				sum_log_p <- sum_log_p + log(1 - exp(-h))
			}
		}
		if(point == 1) sum_log_p <- sum_log_p + sum(log(x))
		LL <- sum_log_p - n * log(integral)
		if (log) return(LL)
		else return(exp(LL))
	},
	buildDerivs = FALSE
)
#' @rdname dHR
#' @export
rHR_V <- nimbleFunction(
	run = function(n = integer(),
								 b = double(0),
								 sigma = double(0),
								 Xmax = double(0, default = 100),
								 point = integer(0, default = 0)) {
		returnType(double(1))
		out <- numeric(n)
		for (i in 1:n) {
			k <- 0
			while (k == 0) {
				if(point == 0) {
					xrand <- runif(1, 0, Xmax)
				} else {
					xrand <- Xmax * sqrt(runif(1, 0, 1))
				}
				p <- 1-exp(-(xrand / sigma)^(-b))
				k <- rbinom(1, 1, p)
			}
			out[i] <- xrand
		}
		return(out)
	}
)


