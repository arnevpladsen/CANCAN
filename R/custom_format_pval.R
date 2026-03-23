#' custom_format_pval function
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
#' custom_format_pval(param1, param2)
#' @export

custom_format_pval = function(p.value, digits=2, eps=0.0001) {
    rounded.pval = format.pval(p.value, digits=digits, eps=eps)
    if (p.value < eps) {
        return(paste0("<", format(eps, scientific=FALSE)))
    } else {
        return(format(as.numeric(rounded.pval), scientific=FALSE))
    }
}

