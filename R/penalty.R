#' penalty function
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
#' penalty(param1, param2)
#' @export

penalty = function(lambda=50, y=NULL, x=NULL, fold.bounds=c(5,5), correct.variance=T) {
  if (is.null(y)) {
    return(lambda)
  } else {
  	if(correct.variance){
  	  lam = lambda * residual.sdev(y)
  	} else {
  	  lam = lambda
  	}
    if (is.null(x)) {
      return(c(0,rep(lam,length(y)-1)))
    } else {
      d = diff(x)
      d.adjust = d/median(d)
      d.adjust[d.adjust<1/fold.bounds[1]] = 1/fold.bounds[1]
      d.adjust[d.adjust>fold.bounds[2]] = fold.bounds[2]
      lambda.adjust = c(0,lam/d.adjust)
      return(lambda.adjust)
    } 
  }
} 

