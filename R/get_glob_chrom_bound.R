#' get_glob_chrom_bound function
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
#' get_glob_chrom_bound(param1, param2)
#' @export

get_glob_chrom_bound = function(hg, chr.vec=1:22){
    chr.end = hg[-which(hg$arm == "p"), -c(2,3)]
    chr.end = chr.end[chr.end$chr %in% chr.vec, ]
    res = cumsum(chr.end$end.pos[-nrow(chr.end)]) + 0.5
    return(res)
}

