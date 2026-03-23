#' residual.sdev function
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
#' residual.sdev(param1, param2)
#' @export

residual.sdev = function(x, k=25) {
  width = 1+2*k
  if (width > length(x)) {
   warning("Filter width exceeds array length!")
    width = length(x)-1
  }
  xhat = runmed(x, k=width, endrule="median")
  return(mad(x-xhat))
}

