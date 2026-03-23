#' calculate_alpha function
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
#' calculate_alpha(param1, param2)
#' @export

calculate_alpha = function(seg, rho, psi){
  alpha = (1/sum(seg$n.cr, na.rm=T)) * sum(seg$mean.cr/rho*seg$n.cr, na.rm=T) /
    ( psi + ((2*(1-rho)) / rho) )
  return(round(alpha, 7))
}

