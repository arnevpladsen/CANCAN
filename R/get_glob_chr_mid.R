#' get_glob_chr_mid function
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
#' get_glob_chr_mid(param1, param2)
#' @export

get_glob_chr_mid = function(hg, chr.vec=1:22){
    chr.end = hg[-which(hg$arm == "p"), -c(2,3)]
    chr.end = chr.end[chr.end$chr %in% chr.vec, ]
    chr.end$add.glob = cumsum(c(0, chr.end$end.pos[-nrow(chr.end)]))
    res = chr.end$add.glob + (chr.end$end.pos/2)
    names(res) = chr.end$chr
    return(res)
}

