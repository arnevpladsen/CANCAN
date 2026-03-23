#' calculate_error_mu0 function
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
#' calculate_error_mu0(param1, param2)
#' @export

calculate_error_mu0 = function(seg, cn=NULL){
    if(is.null(cn)){
        cn = seg$mu0
    }
    b = seg$mean.baf
    n = seg$n.cr
    res = round( ((cn-pmax(round(cn),0))^2) * n * (1-b), 6)
    return(res)
}

