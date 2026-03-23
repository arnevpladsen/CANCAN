#' format_cr_gatk function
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
#' format_cr_gatk(param1, param2)
#' @export

format_cr_gatk = function(cr.paths, sample.ids, output.dir, suffix=NULL){
    for(i in 1:length(cr.paths)){
        cr.path = cr.paths[i]
        cr = read.table(cr.path, header=T, comment="@")
        colnames(cr) = c("chr", "start", "end", "cr")
        cr$chr = sub("chr", "", cr$chr)
        sample.id = sample.ids[i]
        output.path = paste0(output.dir, "/", sample.id, ifelse(is.null(suffix), "", suffix), "_cancan_copy_ratio.txt")
        write.table(cr, output.path, sep="\t", row.names=F, col.names=T, quote=F)
    }
}

