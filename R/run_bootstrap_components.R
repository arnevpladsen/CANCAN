#' run_bootstrap_components function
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
#' run_bootstrap_components(param1, param2)
#' @export

run_bootstrap_components = function(solution.list, seg, n.iter=100, sc.seg=NULL, error.weights=c(mu=0,mu0=1,mu1=1)){
    res.list = list()
    for(i in 1:length(solution.list)){
        if(nrow(solution.list[[i]]) == 0){
            res.list[[i]] = NA
        } else if(i==4 & length(which(solution.list[[i]]$rho <= 1))==0){
            res.list[[i]] = NA
        } else {
            res.list[[i]] = run_bootstrap(solution.tab=solution.list[[i]], seg=seg, n.iter=n.iter, 
                component=names(solution.list)[i], error.weights=error.weights, sc.seg=sc.seg, max.rho=ifelse(names(solution.list)[i]=="sum", 1, NA))
        }
    }
    names(res.list) = names(solution.list)
    return(res.list)
}

