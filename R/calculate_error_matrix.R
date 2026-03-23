#' calculate_error_matrix function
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
#' calculate_error_matrix(param1, param2)
#' @export

calculate_error_matrix = function(seg, rho.vec=seq(0.1, 1.1, 0.005), psi.vec=seq(1, 7, 0.01), 
    pval.thresh=NULL, error.weights=c(mu=1,mu0=1,mu1=1), sc.seg=NULL){
    if(is.data.frame(sc.seg)){
        clonal.mu = 1:nrow(sc.seg)
        clonal.mu0 = which(sc.seg$mu0 == 0)
        clonal.mu1 = which(sc.seg$mu1 == 0)
    } else {
        clonal.mu = clonal.mu0 = clonal.mu1 = 1:nrow(seg)
    }
    error.mat.mu = matrix(NA, nrow=length(rho.vec), ncol=length(psi.vec), 
        dimnames=list(rho.vec, psi.vec))
    error.list = list(mu=error.mat.mu, mu0=error.mat.mu, mu1=error.mat.mu)
    for(j in 1:length(rho.vec)){
        for(k in 1:length(psi.vec)){
            rho = rho.vec[j] 
            psi = psi.vec[k]
            s = calculate_error_per_segment(seg, rho, psi)
            error.list[['mu']][j,k] = sum(s$mu.error[clonal.mu], na.rm=T)
            error.list[['mu0']][j,k] = sum(s$mu0.error[clonal.mu0], na.rm=T)
            error.list[['mu1']][j,k] = sum(s$mu1.error[clonal.mu1], na.rm=T)   
        }
    }
    error.list[["sum"]] = error.list[["mu0"]]*error.weights["mu0"] + error.list[["mu1"]]*error.weights["mu1"] + error.list[["mu"]]*error.weights["mu"]
    return(error.list)
}

