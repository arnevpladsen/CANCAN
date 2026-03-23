#' calculate_se_mu function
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
#' calculate_se_mu(param1, param2)
#' @export

calculate_se_mu = function(se.cr, rho, alpha){
	res = round(se.cr/(rho*alpha), 6)
	return(res)
}

