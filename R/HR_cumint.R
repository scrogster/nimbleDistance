# Helper functions for computing the integrals of the hazard-rate distance function
#' Numerical hazard-rate detection integrals
#'
#' \code{integralHR} numerically integrates the hazard-rate detection function
#' between two distances. \code{RintegralHR} makes the same calculation
#' available inside compiled nimble code. Most users should use the likelihood
#' functions rather than calling these helpers directly.
#'
#' @name integralHR
#' @aliases RintegralHR
#' @param b shape of the hazard-rate function
#' @param sigma scale of the hazard-rate function
#' @param Xmin lower limit of integration
#' @param Xmax upper limit of integration
#' @param point 1 for point transects, 0 for line transects
#' @keywords internal
#' @export
integralHR <- function(b=5, sigma=30,Xmin,Xmax, point=0){
	Fline <- function(x){1-exp(-(x/sigma)^(-b))} #for line transects
	Fpoint <- function(x){x*(1-exp(-(x/sigma)^(-b)))} #for point transects
	if(point==1) {F=Fpoint} else {F=Fline}
	return(integrate(F,Xmin,Xmax, rel.tol = .Machine$double.eps^0.5)[[1]])
}
#' @rdname integralHR
#' @export
RintegralHR <- nimbleRcall(function(b=double(0), sigma=double(0), Xmin=double(0),
																		Xmax=double(0), point = integer(0)){}, Rfun='integralHR',
													 returnType = double(0))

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
