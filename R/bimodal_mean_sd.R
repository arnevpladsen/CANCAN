#' bimodal_mean_sd function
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
#' bimodal_mean_sd(param1, param2)
#' @export

bimodal_mean_sd = function(data,pi.range=c(0.2,0.8),mu.range=c(0.05,5),sd.range=c(0.05,1),profile=F) {
  n.pi = 14; n.mu = 200; n.sd=20
  theta1 = seq(pi.range[1], pi.range[2], length=n.pi)
  theta2 = seq(mu.range[1], mu.range[2], length=n.mu)
  theta3 = seq(sd.range[1], sd.range[2], length=n.sd)
  opt.val = -10^9
  opt.ijk = c(NA,NA,NA)
  if (profile) {
    prof = matrix(-10^9, n.mu, n.sd)
    rownames(prof) = theta2
    colnames(prof) = theta3
  }
  for (j in 1:n.mu) {
    for (k in 1:n.sd) {
      u = dnorm(data,theta2[j],theta3[k])
      v = dnorm(data,-theta2[j],theta3[k])
      for (i in 1:n.pi) {
        val = sum(log(0.0001 + theta1[i]*u + (1-theta1[i])*v))
        if (profile) {
          prof[j,k] = max(prof[j,k],val)
        }
        if (val > opt.val) {
          opt.val = val
          opt.ijk = c(i,j,k)
        }
      }
    }
  }
  if (profile) {
    list(opt.val=opt.val, pi=theta1[opt.ijk[1]], mu=theta2[opt.ijk[2]],
  	sd=theta3[opt.ijk[3]], profile=prof, mu.levels=theta2, sd.levels=theta3)
  } else {
    list(opt.val=opt.val, pi=theta1[opt.ijk[1]], mu=theta2[opt.ijk[2]],
  	sd=theta3[opt.ijk[3]])
  }
}

