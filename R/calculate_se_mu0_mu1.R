#' calculate_se_mu0_mu1 function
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
#' calculate_se_mu0_mu1(param1, param2)
#' @export

calculate_se_mu0_mu1 = function(mu, se.mu, baf, se.baf, rho){
	x = baf
	var.x = se.baf^2
	y = rho*mu
	var.y = (rho*se.mu)^2	
	res = round(sqrt((x^2*var.y + y^2*var.x + var.x*var.y)) / rho , 8)
	return(res)
}

