#' calculate_error_per_segment function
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
#' calculate_error_per_segment(param1, param2)
#' @export

calculate_error_per_segment = function(seg, rho, psi, delta=0.1){
    alpha = calculate_alpha(seg, rho, psi)
    # mu
    seg$mu = (seg$mean.cr - 2*alpha*(1-rho)) / (rho*alpha)
    seg$se.mu = round(seg$se.cr/(rho*alpha), 8)
    seg$mu.error = calculate_error_mu(seg)
    seg$mu.error.l.adj = seg$mu.error / seg$n.cr
    #t.score.mu = abs(seg$mu-round(seg$mu)) / (seg$se.mu)
    t.score.mu = (delta-abs(seg$mu-round(seg$mu))) / (seg$se.mu)
    seg$pval.mu = pt(q=t.score.mu, df=seg$n.cr-1)
    # mu0
    seg$mu0 = ((seg$mean.baf*((rho*seg$mu) + 2*(1-rho) )) + rho - 1) / rho
    seg$se.mu0 = calculate_se_mu0_mu1(mu=seg$mu, se.mu=seg$se.mu, baf=seg$mean.baf, se.baf=seg$se.baf, rho=rho)
    seg$mu0.error = calculate_error_mu0(seg)	
    seg$mu0.error.l.adj =  seg$mu0.error / seg$n.cr 
    #t.score.mu0 = abs(seg$mu0-round(seg$mu0)) / (seg$se.mu0)
    t.score.mu0 = (delta-abs(seg$mu0-round(seg$mu0))) / (seg$se.mu0)
    seg$pval.mu0 = pt(q=t.score.mu0, df=seg$n.baf-1)
    # mu1
    seg$mu1 = (((1-seg$mean.baf)*( (rho*seg$mu) + 2*(1-rho) )) + rho - 1) / rho
    seg$se.mu1 = calculate_se_mu0_mu1(mu=seg$mu, se.mu=seg$se.mu, baf=1-seg$mean.baf, se.baf=seg$se.baf, rho=rho)
    seg$mu1.error = calculate_error_mu1(seg)	
    seg$mu1.error.l.adj = seg$mu1.error / seg$n.cr
    #t.score.mu1 = abs(seg$mu1-round(seg$mu1)) / (seg$se.mu1)
    t.score.mu1 = (delta-abs(seg$mu1-round(seg$mu1))) / (seg$se.mu1)
    seg$pval.mu1 = pt(q=t.score.mu1, df=seg$n.baf-1)
    return(seg)	
}

