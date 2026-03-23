#' mut_count function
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
#' mut_count(param1, param2)
#' @export

mut_count = function(vaf, cn, rho, germ=NULL) {
 rho = pmin(rho, 0.999) # fix to avoid log of zero in the algorithm
 alpha = rep(NA, length(vaf))
 kappa = rep(NA, length(vaf))
 if(is.null(germ)){germ = rep(FALSE, length(vaf))}
 g = rho/(cn*rho+2*(1-rho))
 d = ceiling(vaf/g)
 d[germ] = ceiling( (vaf[germ]-((1-rho)/2)) / g[germ] )
 for (i in 1:length(vaf)) {
   if (d[i] == 1) {
	#    alpha[i] = vaf[i] 		OLD - this is wrong!!!!!
     alpha[i] = vaf[i]/g[i]     # CORRECTED!
     kappa[i] = 1
   } else if (d[i] <= cn[i]) {
     a = vaf[i]*log(d[i]*g[i]-g[i]) + (1-vaf[i])*log(1-d[i]*g[i]+g[i])
     b = vaf[i]*log(d[i]*g[i]) + (1-vaf[i])*log(1-d[i]*g[i])
     if (a >= b) {
       alpha[i] = 1
       kappa[i] = d[i] - 1
     } else {
       alpha[i] = 1
       kappa[i] = d[i]
     }
   } else if (d[i] > cn[i]) {
     alpha[i] = 1
     kappa[i] = cn[i]
   }
 }
 data.frame(alpha=alpha, kappa=kappa)
}

