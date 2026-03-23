#' refine_local_minima function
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
#' refine_local_minima(param1, param2)
#' @export

refine_local_minima = function(select.component, seg, rho.vec, psi.vec, solution.tab, n.iter=3, sc.seg=NULL, error.weights=NULL){
    if(is.null(error.weights)){
        error.weights = c(mu=1,mu0=1,mu1=1)
    }
    div.factor = 5
    delta.rho = (rho.vec[2]-rho.vec[1])/2
    delta.psi = (psi.vec[2]-psi.vec[1])/2
    tmp.iter = 1
    best.likelihood = solution.tab$error[1]
    while(tmp.iter <= n.iter){
        for(i in 1:nrow(solution.tab)){
            rho.min = pmax(solution.tab$rho[i]-delta.rho, min(rho.vec))
            rho.max = pmin(solution.tab$rho[i]+delta.rho, max(rho.vec))
            psi.min = pmax(solution.tab$psi[i]-delta.psi, min(psi.vec))
            psi.max = pmin(solution.tab$psi[i]+delta.psi, max(psi.vec))
            l.mat = calculate_error_matrix(seg, rho.vec=seq(rho.min,rho.max,delta.rho/div.factor), psi.vec=seq(psi.min, psi.max, delta.psi/div.factor), sc.seg=sc.seg, error.weights=error.weights)
            solution.tab[i, ] = find_all_local_minima(l.mat[[select.component]], n.start.rho=10, n.start.psi=10)[1, ]
        }
        tmp.iter = tmp.iter + 1
        delta.rho = delta.rho/div.factor
        delta.psi = delta.psi/div.factor
        iter.ratio = solution.tab$error[1]/best.likelihood
        best.likelihood = solution.tab$error[1]
        solution.tab = solution.tab[!is.na(solution.tab$rho), ]
    }
    return(solution.tab)
}

