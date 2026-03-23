#' estimate_rho_psi function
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
#' estimate_rho_psi(param1, param2)
#' @export

estimate_rho_psi = function(error.list, rho.range=c(0.2,1), psi.range=c(1,8)){
		er.mat = error.list[['sum']]
		er.mat = er.mat[
			which(rownames(er.mat) >= rho.range[1] & rownames(er.mat) <= rho.range[2] ),
			which(colnames(er.mat) >= psi.range[1] & colnames(er.mat) <= psi.range[2]) 
			] 
		select.min = which(er.mat == min(er.mat))[1]
		sel.col = ceiling(select.min/nrow(er.mat))
		sel.row = which(er.mat[,sel.col] == min(er.mat))
		er.mat[sel.row, sel.col]
		rho = as.numeric(rownames(er.mat)[sel.row])
		rho = rho[ceiling(length(rho)/2)]
		psi = as.numeric(colnames(er.mat)[sel.col])
		res = list(rho=rho, psi=psi)
		return(res)
}

