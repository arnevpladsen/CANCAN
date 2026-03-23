#' pcf2 function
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
#' pcf2(param1, param2)
#' @export

pcf2 = function(x, weights=NULL, penalty) {
    # x, weights, lambda should be numerical vectors of same length p
    # sum(weights)==p, all(weights>0)
  if(is.null(weights)){
    weights=rep(1,length(x))
  } 
  e = 0
  a = w = tvec = c()
  for (k in 1:length(x)) {
    a = c(a,0) + weights[k] * x[k]
    w = c(w,0) + weights[k]
    f = -a*a/w + e + penalty[1:k]
	tk = which.min(f)
    e = c(e, f[tk])
    tvec = c(tvec, tk)
  }
  a = tvec[length(x)]; b = length(x)
  wts = weights[a[1]:b[1]]
  ave = sum(wts * x[a[1]:b[1]])/sum(wts)
  while (a[1] > 1) {
    b = c(a[1]-1, b)
    a = c(tvec[a[1]-1], a)
    wts = weights[a[1]:b[1]]
    ave = c(sum(wts * x[a[1]:b[1]])/sum(wts), ave)
  }
  as.data.frame(cbind(a,b,ave))
}

