#' plot_bimodal_profile function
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
#' plot_bimodal_profile(param1, param2)
#' @export

plot_bimodal_profile = function(obj) {
  par(mfrow=c(2,2))
  par(mar=c(4,4,4,4))
  plot(obj$mu.levels, apply(obj$profile, 1, max), type="l", xlab="mu", ylab="Log-likelihood", col="blue", main="Profile likelihood (mu)")
  abline(v=obj$mu, col="green", lty=2)
  plot(obj$sd.levels, apply(obj$profile, 2, max), type="l", xlab="sd", ylab="Log-likelihood", col="blue", main="Profile likelihood (sd)")
  abline(v=obj$sd, col="green", lty=2)
  image(val$mu.levels, val$sd.levels, val$profile, xlab="mu", ylab="sd", main="Profile likelihood (mu/sd)")
}

