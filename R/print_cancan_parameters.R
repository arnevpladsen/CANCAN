#' print_cancan_parameters function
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
#' print_cancan_parameters(param1, param2)
#' @export

print_cancan_parameters = function(results.dir, sample.ids, suffix, tumor.cr.files, tumor.af.files, mut.paths, centroid.path, normalize.baf, iterations, n.alt.solutions, gene.vec, chr.vec, automatic.error.weights, subsampling.fragment.length, max.gap, cr.filter.path, kmin.cr, kmin.baf, lambda, rho.vec, psi.vec, error.weights, keep.gap.segs, continuous.segment){
    print.paths = paste0(results.dir, "/RESULTS/", sample.ids, "/", sample.ids, "_cancan_parameters", ifelse(is.null(suffix), "", paste0("_", suffix)), ".txt")
    for(i in 1:length(sample.ids)){
        par.tab = data.frame(
            params.names = c("sample.id", "suffix", "run date", "results.dir", "tumor.cr.file", "tumor.af.file", "mut.path", "normalize.baf", "centroid.path", "iterations", "n.alt.solutions", "gene.vec", "chr.vec", "automatic.error.weights", "subsampling.fragment.length", "max.gap", "cr.filter.path", "kmin.cr", "kmin.baf", "lambda", "rho.vec", "psi.vec", "error.weights", "keep.gap.segs", "continuous.segment"), 
            parameters = c(sample.ids[i], ifelse(is.null(suffix), "NULL", suffix), paste(Sys.time()), results.dir,  tumor.cr.files[i], tumor.af.files[i], ifelse(is.null(mut.paths), "NULL", mut.paths[i]), normalize.baf, ifelse(is.null(centroid.path), "NULL", centroid.path), iterations, n.alt.solutions, ifelse(is.null(gene.vec), "NULL", paste(gene.vec, collapse=",")), paste(chr.vec, collapse=","), automatic.error.weights, subsampling.fragment.length, ifelse(is.null(max.gap), "NULL", max.gap), ifelse(is.null(cr.filter.path), "NULL", cr.filter.path), kmin.cr, kmin.baf, lambda, paste("min:", min(rho.vec), ", max:", max(rho.vec)), paste("min:", min(psi.vec), ", max:", max(psi.vec)), paste0("mu=", error.weights[1], ", mu0=", error.weights[2], ", mu1=", error.weights[3]), keep.gap.segs, continuous.segment)
        )
        write.table(par.tab, file=print.paths[i], quote=F, sep="\t", row.names=F, col.names=F)
    }
}


#####################################################################################
## Plot functions
#
