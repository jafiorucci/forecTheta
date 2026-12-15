errorMetric <- function(obs, forec, type="sAPE", statistic="M"){

	if( !any(type==c("AE","SE","APE","sAPE")) ) stop("Error in errorMetric function: this error type has not been implemented.")
	if( !any(statistic==c("M","Md","N")) ) stop("Error in errorMetric function: this statistic has not been implemented.")
	if( is.ts(obs) || is.ts(forec) ){
		obs = as.numeric(obs)
		forec = as.numeric(forec)
	}
	obs = as.matrix(obs)
	forec = as.matrix(forec)
	if(any(dim(obs)!=dim(forec)))  stop("Error in errorMetric function: the dimensions of the vectors are different.")

	if(type == "AE")
		errors = abs(obs - forec)

	if(type == "SE")
		errors = (obs - forec)^2

	if(type == "APE")
		errors = abs( 100*(obs - forec)/obs )

	if(type == "sAPE")
		errors =  abs( 200*(obs - forec)/(abs(obs) + abs(forec)) )

	if(statistic == "M")
		return(  mean(errors, na.rm=TRUE) )

	if(statistic == "Md")
		return(  median(errors, na.rm=TRUE) )

	return( errors )

}

#########################################################################################################################

PI_eval <- function(obs, forec, lower_bounds, upper_bounds,
                    name = c("MSIS", "ACD"), alpha = .05) {
  name <- match.arg(name)
  if (length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=1)
    stop("alpha must be between 0 and 1.")
  y <- as.numeric(forec)
  lo <- as.numeric(lower_bounds)
  hi <- as.numeric(upper_bounds)
  if (!length(y) || length(lo)!=length(y) || length(hi)!=length(y) ||
      any(!is.finite(c(lo,hi,y))) || any(lo>hi))
    stop("Use matching finite observations and ordered interval bounds.")
  if (name=="ACD") return(abs(mean(y>=lo & y<=hi)-(1-alpha)))
  scale <- mean(abs(diff(as.numeric(obs),lag=frequency(obs))))
  if (!is.finite(scale) || scale<=0) stop("Undefined seasonal naive scale.")
  mean(hi-lo+2/alpha*(pmax(lo-y,0)+pmax(y-hi,0)))/scale
}
