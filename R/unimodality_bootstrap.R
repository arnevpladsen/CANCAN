#' unimodality_bootstrap function
#'
#' Description of function
#'
#' Describe what the function does.
#'
#' @param param1 Describe parameter 1
#' @param param2 Describe parameter 2
#'
#' @return Describe return value
#' @examples
#' unimodality_bootstrap(param1, param2)
#' @export

unimodality_bootstrap = function(n.range=c(5:100, seq(110,200, 10), seq(250, 1000, 50), seq(1100, 10000, 100)), 
	n.permut=1000, quant=0.95){
	set.seed(42)
    thresh.vec = rep(NA, length(n.range))
	names(thresh.vec) = n.range
	print("Bootstrapping significance threshold for unimodality test")
	for(i in 1:length(n.range)){
		ratio = rep(NA, n.permut)
		for(j in 1:n.permut){
			tmp = abs(rnorm(n.range[i], 0, 1))
  			tmp = tmp/quantile(tmp, 0.9)
		  	ratio[j] = sum(tmp>0.5)/sum(tmp<=0.5)
		}
		thresh.vec[i] = round(quantile(ratio, quant), 5)
	}
	a = loess(thresh.vec ~ log(n.range) )
	b = predict(a)
	thresh.tab = data.frame(n=n.range, thresh=b)	
	return(thresh.tab)										
}

