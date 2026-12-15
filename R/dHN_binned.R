#' Half-normal distribution for use in \code{nimble} models
#'
#' \code{dHN_binned_V} provide a half-normal detection
#' distribution that can be used directly from R or in \code{nimble}
#' models. The likelihood is conditional on detection within the outermost break;
#' observations outside the breaks have zero density.
#'
#' @aliases dHN_binned dHN_binned_V
#'
#' @name dHN_binned
#' @param x distance observations. either a single value (dHN_binned) or a vector of values (dHN_binned_V)
#' @param sigma scale of the half-normal distribution
#' @param Xmax upper bound for the breaks; must be greater than or equal to \code{max(breaks)}
#' @param breaks vector of breakpoints for binning the data. Starts at zero; the last break is the effective truncation distance.
#' @param point integer/logical, if 1 use point-transect bin probabilities, if 0 (default) use line-transect
#' @param log if TRUE, return the log-likelihood
#' @param n   number of random values to generate
#'
#' @author Michael Scroggie
#'
#' @keywords half normal.
#' @examples
#' #direct invocation of functions from R to evaluate the likelihood
#' dHN_binned_V(x=c(20, 21, 41, 66),  sigma=40, breaks=seq(0, 100, by=25), Xmax=100)
#'set.seed(4417)
#'N=1000
#'true_y<-runif(N, 0, 100)
#'#half normal truth
#'sigma_true<-40
#'Xmax=60
#'#half-normal detection
#'p_detect<- exp(-true_y^2/(2*sigma_true^2))
#'plot(p_detect~true_y, type="p")
#'detect<-rbinom(N, 1, p_detect)
#'#observations
#'y<-true_y[detect==1 & true_y<Xmax]
#'nind<-length(y)
#'hist(y, breaks=20)
#'	distCodeV<-nimbleCode({
#'  y[1:nind]~dHN_binned_V(sigma, Xmax=60, point=0, breaks=br[1:4])
#'  sigma~dunif(10, 70)
#'  })
#'
#'#inits and monitors
#'inits <- function() list(sigma=50)
#'params <- c("sigma")
#'
#'#generate some MCMC samples
#'samples <- nimbleMCMC(
#'	code = distCodeV,
#'	data=list(y=y),
#'	constants = list(nind=nind, br=seq(0, 60, by=20)),
#'	inits = inits,
#'	monitors = params,
#'	niter = 5000,
#'	nburnin = 0)
#'
#'plot(samples[,"sigma"], col="red", type="l")
#'abline(h=sigma_true)
#'
#' @rdname dHN_binned
#' @export
dHN_binned<- nimbleFunction(
	run = function(x = double(0),  #scalar distance observation
								 sigma = double(0), #scalar sigma
								 Xmax = double(0, default=100),  #right truncation distance
								 point = integer(0, default=0), #1 for point transects, 0 for lines
								 breaks=double(1),  #vector of breaks
								 log = integer(0, default = 0)) {
		returnType(double(0))
		#check consistency of breakpoints
		if(x < 0 | x > max(breaks)) {
			if(log) return(-Inf) else return(0)
		}
		if(max(breaks)>Xmax){nimStop("break greater than Xmax")}
		if(min(breaks)!=0){nimStop("expect minimum break at zero")}
		nbins <- length(breaks) - 1
		#cumulative mass at each break; differences give bin masses
		#(line: integral of the detection function; point: integral of x times it)
		#(line masses use upper-tail probabilities, which keep far-tail bins accurate)
		Fb <- numeric(length(breaks))
		if(point == 0) {
			Fb <- -pnorm(breaks / sigma, lower.tail = FALSE)
		} else {
			Fb <- -exp(-breaks * breaks / (2 * sigma * sigma))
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


#' @rdname dHN_binned
#' @export
rHN_binned<- nimbleFunction(
	run = function(n = integer(),
								 sigma = double(0),
								 Xmax  = double(0, default=100),
								 point = integer(0, default=0),
								 breaks=double(1)) { #vector of breaks
		returnType(double(0))
		#sample only within the breaks, matching the conditional likelihood
		Xtrunc <- max(breaks)
		k<-0
		while(k==0){
			if(point==0) {xrand<-runif(1, 0, Xtrunc)} else
			{randpoint<-runif(2, -Xtrunc, Xtrunc)
			xrand<-sqrt(sum(randpoint^2))}
			p=exp(-(xrand^2)/(2*sigma^2))
			detect<-rbinom(1, 1, p)
			k= xrand*detect <Xtrunc & xrand*detect >0
		}
		return(xrand)
	}
)


#' @rdname dHN_binned
#' @export
dHN_binned_V<- nimbleFunction(
	run = function(x = double(1),  #vector of distance observation
								 sigma = double(0), #scalar sigma
								 Xmax = double(0, default=100),  #right truncation distance
								 point = integer(0, default=0), #1 for point transects, 0 for lines
								 breaks=double(1),  #vector of breaks
								 log = integer(0, default = 0)) {
		returnType(double(0))
		#check consistency of breakpoints
		if(min(x) < 0 | max(x) > max(breaks)) {
			if(log) return(-Inf) else return(0)
		}
		if(max(breaks)>Xmax){nimStop("break greater than Xmax")}
		if(min(breaks)!=0){nimStop("expect minimum break at zero")}
		nbins <- length(breaks) - 1
		#bin totals; left edge inclusive so distances on a break are counted
		xtots <- numeric(nbins)
		for(i in 1:nbins){
			xtots[i] <- sum(x >= breaks[i] & x < breaks[i+1])
		}
		#cumulative mass at each break; differences give bin masses
		#(line masses use upper-tail probabilities, which keep far-tail bins accurate)
		Fb <- numeric(length(breaks))
		if(point == 0) {
			Fb <- -pnorm(breaks / sigma, lower.tail = FALSE)
		} else {
			Fb <- -exp(-breaks * breaks / (2 * sigma * sigma))
		}
		p <- numeric(nbins)
		for(i in 1:nbins){
			p[i] <- Fb[i+1] - Fb[i]
		}
		#condition on detection within the breaks, so probabilities sum to one
		p <- p / sum(p)
		#distances exactly at the last break belong to the last bin
		xtots[nbins] <- xtots[nbins] + sum(x == breaks[nbins+1])
		# multinomial log-likelihood for the observed bin counts
		LL <- dmulti(x=xtots, size=sum(xtots), prob=p, log=TRUE)
		if(log){ return(LL) } else return(exp(LL))
	}
)

#' @rdname dHN_binned
#' @export
rHN_binned_V<- nimbleFunction(
	run = function(n = integer(),
								 sigma = double(0),
								 Xmax  = double(0, default=100),
								 point = integer(0, default=0),
								 breaks=double(1)) {  #vector of breaks
		returnType(double(1))
		#sample only within the breaks, matching the conditional likelihood
		Xtrunc <- max(breaks)
		out<-numeric(n)
		for(i in 1:n) {
			k<-0
			while(k==0){
				if(point==0) {xrand<-runif(1, 0, Xtrunc)} else
				{randpoint<-runif(2, -Xtrunc, Xtrunc)
				xrand<-sqrt(sum(randpoint^2))}
				p=exp(-(xrand^2)/(2*sigma^2))
				detect<-rbinom(1, 1, p)
				k= xrand*detect <Xtrunc & xrand*detect >0
			}
			out[i]<-xrand
		}
		return(out)
	}
)

