#' calculate_mu0_mu1 function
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
#' calculate_mu0_mu1(param1, param2)
#' @export

calculate_mu0_mu1 = function(mu, baf, rho){
	res = round( ((baf*( (rho*mu) + 2*(1-rho) )) + rho - 1) / rho, 6)
	return(res)
}	

