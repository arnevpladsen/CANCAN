#' bootstrap_error function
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
#' bootstrap_error(param1, param2)
#' @export

bootstrap_error = function(seg, rho, psi, n.iter=100, component="sum", error.weights=c(mu=1,mu0=1,mu1=1), sc.seg=NULL){
    set.seed(42)
    alpha = calculate_alpha(seg, rho, psi)
    # Define clonal segments
    if(is.data.frame(sc.seg)){
        clonal.mu = 1:nrow(sc.seg)
        clonal.mu0 = which(sc.seg$mu0 == 0)
        clonal.mu1 = which(sc.seg$mu1 == 0)
    } else {
        clonal.mu = clonal.mu0 = clonal.mu1 = 1:nrow(seg)
    }
    res.list = list()	
    # Bootstrap cr and BAF
    cr.tab = baf.tab = iter.tab = matrix(NA, nrow=nrow(seg), ncol=n.iter)
    cr.not.na = which(!is.na(seg$se.cr))
    cr.tab[cr.not.na, ] = apply(cr.tab[cr.not.na, ], 2, function(x) pmax(rnorm(n=length(cr.not.na), mean=seg$mean.cr[cr.not.na], sd=seg$se.cr[cr.not.na]), 0))
    mu.iter.tab = apply(cr.tab, 2, function(x) round(calculate_mu(x, alpha, rho), 3))
    baf.not.na = which(!is.na(seg$mean.baf))
    baf.tab[baf.not.na, ] = apply(baf.tab[baf.not.na, ], 2, function(x) pmin(pmax(rnorm(n=length(baf.not.na), mean=seg$mean.baf[baf.not.na], sd=seg$se.baf[baf.not.na]),0),1))      
    for(i in 1:n.iter){
        baf.tab[which(baf.tab[,i]>0.5), i] = 1-baf.tab[which(baf.tab[,i]>0.5), i]
    }
    mu0.iter.tab = mu1.iter.tab = iter.tab
    for(i in 1:n.iter){
        mu0.iter.tab[, i] = calculate_mu0_mu1(mu=mu.iter.tab[,i], baf=baf.tab[,i], rho)
    }
    mu1.iter.tab = mu.iter.tab - mu0.iter.tab
    # Calculate error
    mu.iter.tab.error = apply(mu.iter.tab, 2, function(mu) calculate_error_mu(seg=seg, cn=mu))
    mu0.iter.tab.error = apply(mu0.iter.tab, 2, function(mu0) calculate_error_mu0(seg=seg, cn=mu0))	
    mu1.iter.tab.error = apply(mu1.iter.tab, 2, function(mu1) calculate_error_mu1(seg=seg, cn=mu1))	
    if(component=="sum"){
        res = as.numeric(sapply(1:n.iter, function(x) 
            sum(mu.iter.tab.error[clonal.mu, x], na.rm=T)*error.weights["mu"] + 
            sum(mu0.iter.tab.error[clonal.mu0,x], na.rm=T)*error.weights["mu0"] + 
            sum(mu1.iter.tab.error[clonal.mu1,x], na.rm=T)*error.weights["mu1"] 
            ))
        return(res)	
    } else if(component=="mu"){
        return(sapply(1:n.iter, function(x) sum(mu.iter.tab.error[,x], na.rm=T)))
    } else if(component=="mu0"){
        return(sapply(1:n.iter, function(x) sum(mu0.iter.tab.error[,x], na.rm=T)))
    } else if(component=="mu1"){
        return(sapply(1:n.iter, function(x) sum(mu1.iter.tab.error[,x], na.rm=T)))
    }		 	
}

