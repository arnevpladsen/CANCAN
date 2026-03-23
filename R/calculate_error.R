#' calculate_error function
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
#' calculate_error(param1, param2)
#' @export

calculate_error = function(cn, se, n.probes, fudge.factor, min.value=0){
    res =  round( ((cn-pmax(round(cn),min.value))^2) * sqrt(n.probes), 6)
    return(res)
}

