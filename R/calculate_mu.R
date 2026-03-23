#' calculate_mu function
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
#' calculate_mu(param1, param2)
#' @export

calculate_mu = function(cr, alpha, rho){
	res = round((cr - 2*alpha*(1-rho)) / (rho*alpha), 6)
}	
	
