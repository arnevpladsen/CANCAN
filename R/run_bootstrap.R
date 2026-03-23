#' run_bootstrap function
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
#' run_bootstrap(param1, param2)
#' @export

run_bootstrap = function(solution.tab, seg, n.iter=100, component="sum", error.weights=c(mu=0,mu0=1,mu1=1), sc.seg=NULL, max.rho=NA){		
    if(!is.na(max.rho)){
        solution.tab = solution.tab[solution.tab$rho <= max.rho, ]
    }    
    solution.tab$bootstrap.error = NA		
    bs.list = list()
    for(i in 1:nrow(solution.tab)){
        bs.list[[i]] = log10(bootstrap_error(seg, rho=solution.tab$rho[i], 
        psi=solution.tab$psi[i], n.iter=n.iter, component=component, error.weights=error.weights, sc.seg=sc.seg))
            solution.tab$bootstrap.error[i] = round(median(bs.list[[i]], na.rm=T), 5)
    }
    solution.tab$sign.diff = NA
    solution.tab$sign.diff[1] = 0
    if(nrow(solution.tab)>1){
        for(i in 2:nrow(solution.tab)){
            solution.tab$sign.diff[i] = ifelse(quantile(bs.list[[i]], 0.1)<quantile(bs.list[[1]], 0.9), 0, 1)
        }
    }
    equal.solutions = which(solution.tab$sign.diff == 0)
    best.solution = equal.solutions[which(solution.tab$psi[equal.solutions] == 
        min(solution.tab$psi[equal.solutions]))][1]
    new.order = c(best.solution, equal.solutions[!equal.solutions==best.solution], (1:nrow(solution.tab))[-equal.solutions])
    solution.tab = solution.tab[new.order, ]
    bs.list = bs.list[new.order]
    n.solutions = min(length(equal.solutions)+2, nrow(solution.tab))
    bs.list = bs.list[1:n.solutions]
    solution.tab = solution.tab[1:n.solutions, ] 
    res.list = list()
    for(i in 1:nrow(solution.tab)){
        res.list[[i]] = list()
        res.list[[i]][["purity"]] = solution.tab$rho[i]
        res.list[[i]][["ploidy"]] = solution.tab$psi[i]
        res.list[[i]][["error"]] = solution.tab$error[i]
        res.list[[i]][["bootstrap.error.median"]] = solution.tab$bootstrap.error[i]
        res.list[[i]][["bootstrap"]] = bs.list[[i]]
    }
    return(res.list)  
}

