#' format_cr function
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
#' format_cr(param1, param2)
#' @export

format_cr = function(cr, hg, cr.filter.path=NULL, chr.vec=1:22){
    if(!is.null(cr.filter.path)){
        cr.filter = readRDS(cr.filter.path)
        select.exclude = which(paste0(cr$chr, "_", cr$start) %in% cr.filter)
        cr = cr[-select.exclude, ]
    }
    cr = cr[cr$chr %in% chr.vec, ]
    cr$pos = round((cr$start + cr$end)/2)
    cr = convert_glob_pos(cr, hg)
    return(cr)
}

