# Cumulative detection integral from 0 to X, in closed form via the upper
# incomplete gamma function (valid for b > 1 for lines, b > 2 for points).
# Falls back to numerical integration outside that range.
#' Cumulative detection integral for the hazard-rate function
#'
#' Internal helper used by the binned hazard-rate likelihoods and random
#' generators. Exported so that nimble can find it when compiling them.
#'
#' @param X upper limit of integration
#' @param b shape of the hazard rate function
#' @param sigma scale of the hazard rate function
#' @param point 1 for point transects, 0 for lines
#' @keywords internal
#' @export
HR_cumint <- nimbleFunction(
	run = function(X = double(0),
								 b = double(0),
								 sigma = double(0),
								 point = integer(0, default = 0)) {
		returnType(double(0))
		if(X <= 0) {
			val <- 0.0
		} else if((point == 0 & b > 1) | (point == 1 & b > 2)) {
			cc <- (X/sigma)^(-b)
			am <- -(1 + point)/b
			G <- (gamma(1 + am) * pgamma(cc, 1 + am, lower.tail = FALSE) - cc^am * exp(-cc)) / am
			if(point == 0) {
				val <- X - sigma/b * G
			} else {
				val <- X*X/2 - sigma*sigma/b * G
			}
		} else {
			val <- RintegralHR(b, sigma, 0, X, point)
		}
		return(val)
	},
	buildDerivs = FALSE
)

#' Hazard rate distribution for use in \code{nimble} models
#'
#' \code{dHR_binned_V} provides a hazard-rate detection
#' distribution for binned data that can be used directly from R or in \code{nimble}
#' models.
#'
#' @aliases dHR_binned dHR_binned_V
#'
#' @name dHR_binned
#' @param x distance data. either a single value (dHR_binned) or a vector of values (dHR_binned_V). As data are binned these
#' can be any values within the bounds of each bin (e.g. a midpoint).
#' @param b shape of the hazard rate function
#' @param sigma scale of the hazard rate function
#' @param Xmax right truncation distance for integration of the likelihood function
#' @param breaks vector of break points for binning. Starts at zero; the last break is the effective truncation distance.
#' @param point integer/logical, if 1 use point-transect bin probabilities, if 0 (default) use line-transect
#' @param log if TRUE, return the log-likelihood
#' @param n   number of random values to generate
#'
#' @author Michael Scroggie
#'
#' @keywords hazard rate
#' @examples
#' #direct invocation of functions from R to evaluate likelihoods
#' dHR_binned_V(x=c(20, 21, 41), b=1, sigma=40, Xmax=100, breaks=seq(0, 100, by=20), log=1)
#'
#'set.seed(5061)
#'N=500
#'true_y<-runif(N, 0, 100)
#'sigma_true<-40
#'b_true<- 5
#'#detection
#'p_detect<- 1-exp(-(true_y/sigma_true)^(-b_true))
#'plot(p_detect~true_y, type="p")
#'detect<-rbinom(N, 1, p_detect)
#'y<-true_y[detect==1]
#'rug(y, side=1)
#'nind<-length(y)
#'hist(y, breaks=20)
#'
#'distCode_binned<-nimbleCode({
#'	y[1:nind]~dHR_binned_V(b=b, sigma=sigma, Xmax=100, point=0, breaks=br[1:6])
#'	sigma~dunif(10, 70)
#'	b~dunif(2, 20)
#'})
#'#inits and monitors
#'inits <- function() list(sigma=50, b=5)
#'params <- c("sigma", "b")
#'
#'#generate some MCMC samples
#'samples <- nimbleMCMC(
#'	code = distCode_binned,
#'	data=list(y=y, br=seq(0, 100, by=20)),
#'	constants = list( nind=nind),
#'	inits = inits,
#'	monitors = params,
#'	niter = 5000,
#'	nburnin = 1000)
#'
#'plot(samples[,"sigma"]~samples[,"b"], type="o", cex=0.5, pch=16, col="#33333333",
#'		 ylab="sigma", xlab="b")
#'points(x=mean(samples[,"b"]), y=mean(samples[,"sigma"]), pch=16, col="green")
#'points(x=b_true, y=sigma_true, col="red", pch=16)
#'title(main="Red=truth, Green=posterior mean, Grey=samples")
#'
#'#Fitting the same model one distance at a time using dHR_binned - very slow.
#'distCode_binned_scalar<-nimbleCode({
#'for(i in 1:nind){
#'	y[i]~dHR_binned(b=b, sigma=sigma, Xmax=100, point=0, breaks=br[])
#'}
#'sigma~dunif(10, 70)
#'b~dunif(2, 20)
#'})
#'#inits and monitors
#'inits <- function() list(sigma=50, b=5)
#'params <- c("sigma", "b")
#'
#'#generate some MCMC samples
#'samples <- nimbleMCMC(
#'	code = distCode_binned_scalar,
#'	data=list(y=y, br=seq(0, 100, by=20)),
#'	constants = list(nind=nind),
#'	inits = inits,
#'	monitors = params,
#'	niter = 5000,
#'	nburnin = 1000)
#'plot(samples[,"sigma"]~samples[,"b"], type="p", cex=0.5, pch=16, col="#33333333")
#'points(x=mean(samples[,"b"]), y=mean(samples[,"sigma"]), pch=16, col="blue")
#'points(x=b_true, y=sigma_true, col="red", pch=16)
#'title(main="Red=truth, Blue=posterior mean, Grey=samples")
#'
#' @rdname dHR_binned
#' @export
dHR_binned_V<- nimbleFunction(
	run = function(x = double(1),  #vector of distance observation
								 b = double(0),
								 sigma = double(0), #scalar sigma
								 Xmax = double(0, default=100),  #right truncation distance
								 point = integer(0, default=0),
								 breaks=double(1),  #vector of breaks
								 log = integer(0, default = 0)) {
		returnType(double(0))
		#check consistency of breakpoints
		if(min(x)<0){nimStop("Error: Distance less than zero")}
		if(max(breaks)>Xmax){nimStop("Error: break greater than Xmax")}
		if(min(breaks)!=0){nimStop("Error: expect minimum break at zero")}
		nbins <- length(breaks) - 1
		#bin totals; left edge inclusive, and distances at the last break go in the last bin
		xtots <- numeric(nbins)
		for(i in 1:nbins){
			xtots[i] <- sum(x >= breaks[i] & x < breaks[i+1])
		}
		xtots[nbins] <- xtots[nbins] + sum(x == breaks[nbins+1])
		#cumulative detection integral at each break, once per evaluation
		Fb <- numeric(length(breaks))
		for(j in 1:length(breaks)){
			Fb[j] <- HR_cumint(breaks[j], b, sigma, point)
		}
		p <- numeric(nbins)
		for(i in 1:nbins){
			p[i] <- Fb[i+1] - Fb[i]
		}
		#condition on detection within the breaks, so probabilities sum to one
		p <- p / sum(p)
		# multinomial log-likelihood for the observed bin counts
		LL <- dmulti(x=xtots, size=sum(xtots), prob=p, log=TRUE)
		if(log){ return(LL) } else return(exp(LL))
	}
)

#' @rdname dHR_binned
#' @export
rHR_binned_V<- nimbleFunction(
	run = function(n = integer(),
								 b = double(0),
								 sigma = double(0), #scalar sigma
								 Xmax = double(0, default=100),  #right truncation distance
								 point = integer(0, default=0),
								 breaks=double(1)) {
		returnType(double(1))
		#sample only within the breaks, matching the conditional likelihood
		Xtrunc <- max(breaks)
		out <- numeric(n)
		for(i in 1:n){
			k <- 0
			while(k==0){
				if(point==0) {xrand <- runif(1, 0, Xtrunc)} else
				{randpoint <- runif(2, -Xtrunc, Xtrunc)
				xrand <- sqrt(sum(randpoint^2))}
				p <- 1-exp(-(xrand/sigma)^(-b))
				if(xrand < Xtrunc) {k <- rbinom(1, 1, p)}
			}
			out[i] <- xrand
		}
		return(out)
	}
)

#' @rdname dHR_binned
#' @export
dHR_binned<- nimbleFunction(
	#just use lines rather than transect as POC.
	run = function(x = double(0),  #single distance observation
								 b = double(0),
								 sigma = double(0), #scalar sigma
								 Xmax = double(0, default=100),  #right truncation distance
								 point = integer(0, default=0),
								 breaks=double(1),  #vector of breaks
								 log = integer(0, default = 0)) {
		returnType(double(0))
		#check consistency of breakpoints
		if(x<0){nimStop("Error: Distance less than zero")}
		if(max(breaks)>Xmax){nimStop("Error: break greater than Xmax")}
		if(min(breaks)!=0){nimStop("Error: expect minimum break at zero")}
		nbins <- length(breaks) - 1
		#cumulative detection integral at each break
		Fb <- numeric(length(breaks))
		for(j in 1:length(breaks)){
			Fb[j] <- HR_cumint(breaks[j], b, sigma, point)
		}
		p <- numeric(nbins)
		for(i in 1:nbins){
			p[i] <- Fb[i+1] - Fb[i]
		}
		#condition on detection within the breaks, so probabilities sum to one
		p <- p / sum(p)
		#log-probability of the bin containing x (categorical, one observation)
		LL <- -Inf
		for(i in 1:nbins){
			if(x >= breaks[i] & (x < breaks[i+1] | (i == nbins & x == breaks[nbins+1]))) {LL <- log(p[i])}
		}
		if(log){ return(LL) } else return(exp(LL))
	}
)

#' @rdname dHR_binned
#' @export
rHR_binned<- nimbleFunction(
	run = function(n = integer(),
								 b = double(0),
								 sigma = double(0), #scalar sigma
								 Xmax = double(0, default=100),  #right truncation distance
								 point = integer(0, default=0),
								 breaks=double(1)) {
		returnType(double(0))
		#sample only within the breaks, matching the conditional likelihood
		Xtrunc <- max(breaks)
		k <- 0
		while(k==0){
			if(point==0) {xrand <- runif(1, 0, Xtrunc)} else
			{randpoint <- runif(2, -Xtrunc, Xtrunc)
			xrand <- sqrt(sum(randpoint^2))}
			p <- 1-exp(-(xrand/sigma)^(-b))
			if(xrand < Xtrunc) {k <- rbinom(1, 1, p)}
		}
		return(xrand)
	}
)
