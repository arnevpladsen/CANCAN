#' format_af_gatk function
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
#' format_af_gatk(param1, param2)
#' @export

format_af_gatk = function(af.paths, sample.ids, output.dir, suffix=NULL) {
    for(i in 1:length(af.paths)){
        af = read.table(af.paths[i], header=T, comment.char="@")
        colnames(af) = c("chr", "pos", "ref_count", "alt_count", "ref", "alt")
            af$chr = sub("chr", "", af$chr)
        sample.id = sample.ids[i]
        output.path = paste0(output.dir, "/", sample.id, ifelse(is.null(suffix), "", suffix), "_cancan_allele_frequency.txt")
        write.table(af, output.path, sep="\t", row.names=F, col.names=T, quote=F)

    }
}

