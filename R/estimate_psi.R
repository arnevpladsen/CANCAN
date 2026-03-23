#' estimate_psi function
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
#' estimate_psi(param1, param2)
#' @export

estimate_psi = function(er.mat, rho.range=c(0,2), psi.range=c(1,8)){
		er.mat = er.mat[
			which(rownames(er.mat) >= rho.range[1] & rownames(er.mat) <= rho.range[2] ),
			which(colnames(er.mat) >= psi.range[1] & colnames(er.mat) <= psi.range[2]) 
			] 
		select.min = which(er.mat == min(er.mat))[1]
		sel.col = ceiling(select.min/nrow(er.mat))
		psi = as.numeric(colnames(er.mat)[sel.col])
		return(psi)
}

