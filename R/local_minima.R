#' local_minima function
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
#' local_minima(param1, param2)
#' @export

local_minima = function(error.list, seg, rho.vec, psi.vec, n.iter=3, sc.seg=NULL, error.weights=NULL) {  
    solution.list = list()
    for(i in 1:length(error.list)){
        solution.list[[i]] = find_all_local_minima(error.list[[i]])
        if(nrow(solution.list[[i]])==0){next}
        solution.list[[i]] = refine_local_minima(select.component=names(error.list)[i], seg=seg, rho.vec=rho.vec, psi.vec=psi.vec, solution.tab=solution.list[[i]], n.iter=n.iter, sc.seg=sc.seg, error.weights=error.weights)
    }
    names(solution.list) = names(error.list)
    return(solution.list)
}

