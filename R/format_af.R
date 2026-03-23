#' format_af function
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
#' format_af(param1, param2)
#' @export

format_af = function(input.path){	
    baf.tab = read.table(input.path, header=T)
    het.var = paste0(baf.tab$chr, "_", baf.tab$pos, "_", 
        baf.tab$ref, "_", baf.tab$alt)
    out.tab = as.data.frame(matrix(NA, ncol=6, nrow=nrow(baf.tab), 
        dimnames=list(het.var, c("chr", "pos", "baf", "ref_count", "alt_count", "tot_count"))))
    out.tab$chr = baf.tab$chr
    out.tab$pos = baf.tab$pos
    out.tab$baf = round(baf.tab$alt_count/(baf.tab$ref_count + baf.tab$alt_count), 5)
    out.tab$ref_count = baf.tab$ref_count
    out.tab$alt_count = baf.tab$alt_count
    out.tab$tot_count = baf.tab$ref_count + baf.tab$alt_count
    return(out.tab)
}

#
