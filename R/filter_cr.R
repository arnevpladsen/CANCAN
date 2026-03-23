#' filter_cr function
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
#' filter_cr(param1, param2)
#' @export

filter_cr = function(mean.vec.path, se.vec.path, output.path, mean.dev.thresh=0.25, se.dev.thresh=2){
    mean.vec = readRDS(mean.vec.path)
    se.vec = readRDS(se.vec.path)
    mean.exclude = names(mean.vec)[abs(mean.vec-1) > mean.dev.thresh]
    se.exclude = names(se.vec)[se.vec > (median(se.vec, na.rm=T)*se.dev.thresh)]
    targets.exclude = unique(c(mean.exclude, se.exclude))
    saveRDS(targets.exclude, output.path)
}

