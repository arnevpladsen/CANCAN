#' calculate_ploidy function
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
#' calculate_ploidy(param1, param2)
#' @export

calculate_ploidy = function(seg){
  res = round(sum(seg$length/sum(seg$length)*seg$total.cn), 2)
  return(res)
}

