#' plot.pcf2 function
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
#' plot.pcf2(param1, param2)
#' @export

plot.pcf2 = function(obj, dat=NULL) {
  if (is.null(dat))  {
     plot(0,0,xlim=c(min(obj[,1]), max(obj[,2])),ylim=c(min(obj[,3])-0.2, max(obj[,3])+0.2),type="n")
  } else {
    plot(dat, pch=".")
  }
  segments(obj[,1], obj[,3], obj[,2], obj[,3], col="red")
}

