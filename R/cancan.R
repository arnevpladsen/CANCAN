#' cancan function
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
#' cancan(param1, param2)
#' @export

cancan = function(seg, mut=NULL, hg, iterations=1, rho.vec=seq(0.1, 1.1, 0.01), psi.vec=seq(1, 7, 0.02), gene.ref=NULL, error.weights=c(mu=0,mu0=1,mu1=1), n.alternative.solutions=2, chr.vec=1:22, automatic.error.weights=F, continuous.segment=F){
    # Iterative loop
    seg = seg[!seg$mean.cr==0, ]
    res.list = list()
    sc.seg = as.data.frame(matrix(0, nrow=nrow(seg), ncol=3, dimnames=list(NULL, c("mu", "mu0", "mu1"))))
    for(i in 1:iterations){	
        res.list[[i]] = list()
        error.list = calculate_error_matrix(seg, rho.vec=rho.vec, psi.vec=psi.vec, error.weights=error.weights, sc.seg=sc.seg)
        solution.list = local_minima(error.list=error.list, seg=seg, rho.vec=rho.vec, psi.vec=psi.vec, n.iter=3, error.weights=error.weights, sc.seg=sc.seg)
        bootstrap.list = run_bootstrap_components(solution.list, seg, n.iter=100, sc.seg=sc.seg, error.weights=error.weights)
        if(automatic.error.weights){
            mu0.2.best.purity = unlist(lapply(bootstrap.list[["mu0"]], function(x) x$purity))[1:2] 
            mu1.2.best.purity = unlist(lapply(bootstrap.list[["mu1"]], function(x) x$purity))[1:2] 
            mu0.exclude = length(which(mu0.2.best.purity>1))==2
            mu1.exclude = length(which(mu1.2.best.purity>1))==2
            if(mu0.exclude & mu1.exclude){
                bootstrap.list[["sum"]] = NA
            } else if(mu0.exclude | mu1.exclude) {
                error.weights["mu0"] = ifelse(mu0.exclude, 0, 1)
                error.weights["mu1"] = ifelse(mu1.exclude, 0, 1)
                error.list = calculate_error_matrix(seg, rho.vec=rho.vec, psi.vec=psi.vec, error.weights=error.weights, sc.seg=sc.seg)
                solution.list = local_minima(error.list=error.list, seg=seg, rho.vec=rho.vec, psi.vec=psi.vec, n.iter=3, error.weights=error.weights, sc.seg=sc.seg)
                bootstrap.list = run_bootstrap_components(solution.list, seg, n.iter=100, sc.seg=sc.seg, error.weights=error.weights)  
            }  
        }
        if(is.na(unlist(bootstrap.list[["sum"]])[1])){
            rho = 1
            psi = 2
            res.list[[i]][["cancan.passed"]] = FALSE
        } else {
            rho = bootstrap.list[["sum"]][[1]][["purity"]]
            psi = bootstrap.list[["sum"]][[1]][["ploidy"]]
            res.list[[i]][["cancan.passed"]] = TRUE
        }
        seg.error = calculate_error_per_segment(seg, rho, psi)
        as.cn = calculate_allele_specific_profile(seg.error, rho, psi, hg=hg, continuous.segment=continuous.segment)
        res.list[[i]][["purity"]] = rho
        res.list[[i]][["ploidy"]] = psi
        res.list[[i]][["as.cn"]] = as.cn
        res.list[[i]][["seg.error"]] = seg.error
        res.list[[i]][["error.list"]] = error.list	
        res.list[[i]][["bootstrap"]] = bootstrap.list
        res.list[[i]][["error.weights"]] = error.weights
        if(iterations>1){
            next.sc.seg = update_sc_seg(sc.seg, seg.error, pval.thresh=0.01, iter=i, max.fraq.sc=0.5, iter.fraq.sc=0.1)
            if(identical(next.sc.seg, sc.seg)){ 
                print(paste("No more subclonal segments after", i, "iterations"))   
                break 
            } else {
                sc.seg = next.sc.seg
            }
        }
    }
    names(res.list) = paste0("iteration_", 1:length(res.list))
    # Prepare main results object
    cancan.res = res.list[[length(res.list)]]
    if(length(res.list) > 1){
        cancan.res[["iterations"]] = res.list[-length(res.list)]
    }
    if(!is.null(mut)){
        cancan.res[["mutation.cn"]] = cn_mut(mut, cancan.res, chr.vec=chr.vec) 
    }
    if(!is.null(gene.ref)){ 
        cancan.res[["gene.cn"]] = cn_gene_annotation(cancan.res[["as.cn"]], gene.ref, chr.vec=chr.vec)
    }
    # Report results for alternative copy number solutions
    n.alternative.solutions = min( c(n.alternative.solutions, length(cancan.res[["bootstrap"]][["sum"]])-1) )
    if(n.alternative.solutions > 0 & cancan.res[["cancan.passed"]]==T){
        cancan.res[["alternative.solutions"]] = list()
        for(i in 1:n.alternative.solutions){
            cancan.res[["alternative.solutions"]][[i]] = list()
            names(cancan.res[["alternative.solutions"]])[i] = paste0("alternative.solution.", i)
            rho = cancan.res[["bootstrap"]][["sum"]][[i+1]][["purity"]]
            cancan.res[["alternative.solutions"]][[i]][["purity"]] = rho
            psi = cancan.res[["bootstrap"]][["sum"]][[i+1]][["ploidy"]]
            cancan.res[["alternative.solutions"]][[i]][["ploidy"]] = psi
            seg.error = calculate_error_per_segment(seg, rho, psi)
            as.cn = calculate_allele_specific_profile(seg.error, rho, psi, hg=hg, continuous.segment=continuous.segment)
            cancan.res[["alternative.solutions"]][[i]][["as.cn"]] = as.cn
            cancan.res[["alternative.solutions"]][[i]][["seg.error"]] = seg.error
            cancan.res[["alternative.solutions"]][[i]][["error.list"]] = cancan.res[["error.list"]]
            cancan.res[["alternative.solutions"]][[i]][["bootstrap"]] = cancan.res[["bootstrap"]]
            if(!is.null(mut)){
                cancan.res[["alternative.solutions"]][[i]][["mutation.cn"]] = cn_mut(mut, cancan.res[["alternative.solutions"]][[i]], chr.vec=chr.vec) 
            }
            if(!is.null(gene.ref)){ 
                cancan.res[["alternative.solutions"]][[i]][["gene.cn"]] = cn_gene_annotation(as.cn, gene.ref, chr.vec=chr.vec)
            }
        }
    }
    return(cancan.res)
}

