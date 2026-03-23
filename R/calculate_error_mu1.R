#' calculate_error_mu1 function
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
#' calculate_error_mu1(param1, param2)
#' @export

calculate_error_mu1 = function(seg, cn=NULL){
    if(is.null(cn)){
        cn = seg$mu1
    }
    b = seg$mean.baf
    n = seg$n.cr
    res = round( ((cn-pmax(round(cn),0))^2) * n * b, 6)
    return(res)
}

