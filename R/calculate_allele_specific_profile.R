#' calculate_allele_specific_profile function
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
#' calculate_allele_specific_profile(param1, param2)
#' @export

calculate_allele_specific_profile = function(seg, rho, psi, pval.thresh=0.01, hg, continuous.segment=F){
    est.seg = calculate_error_per_segment(seg, rho, psi)
    cn = est.seg[, match(c("chr", "start.pos", "end.pos", "mu0", "mu1", "mu"), colnames(est.seg))]
    cn$minor.cn.cont = round(cn$mu0, 2)
    cn$major.cn.cont = round(cn$mu1, 2)
    cn$total.cn.cont = round(cn$mu, 2)
    cn$mu = pmax(round(cn$mu), 0)	
    tmp.mu0 = pmax(round(cn$mu0), 0)
    tmp.mu1 = cn$mu-tmp.mu0 
    cn$mu0 = tmp.mu0
    cn$mu1 = tmp.mu1
    x = which(tmp.mu1<tmp.mu0)
    cn$mu1[x] = tmp.mu0[x]
    cn$mu0[x] = tmp.mu1[x]
    colnames(cn)[1:6] = c("chr", "start.pos", "end.pos", "minor.cn", "major.cn", "total.cn")
    p.seg = as.matrix(est.seg[,c("pval.mu", "pval.mu0", "pval.mu1")])
    p.thresh = pval.thresh/length(which(!is.na(p.seg)))
    #p.thresh = 0.05/nrow(cn)
    cn.subclonal = unique(c(which(seg$pval.mu < p.thresh), which(seg$pval.mu0 < p.thresh),  
        which(seg$pval.mu1 < p.thresh)))
    clonal = c(1:nrow(seg))[-cn.subclonal]
    cn.clonal = rep(FALSE, nrow(cn))
    cn.clonal[clonal] = TRUE
    cn$cn.clonal = 0
    cn$cn.clonal[cn.clonal] = 1
    if(continuous.segment){
        cn = continuous_segments(cn, hg)
    }
    return(cn)
}

