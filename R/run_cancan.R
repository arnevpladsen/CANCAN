#' run_cancan function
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
#' run_cancan(param1, param2)
#' @export

run_cancan = function(seg.paths, tumor.ids, output.dir, suffix=NULL, mut.paths=NULL, gene.specific.cn=F, hg, iterations=1, rho.vec=seq(0.1, 1.1, 0.01), psi.vec=seq(1, 7, 0.05), gene.ref=NULL, error.weights=c(mu=0,mu0=1,mu1=1), n.alt.solutions=2, chr.vec=1:22, automatic.error.weights=F, continuous.segment=F){
    n.files = length(tumor.ids)
    print("Running CANCAN:")
    for(i in 1:n.files){
        print(paste("Sample", i, "of", n.files, "-", tumor.ids[i]))
        seg = readRDS(seg.paths[i])[["comb.seg"]] 
        if(!is.null(mut.paths[i])){
            mut = read.table(mut.paths[i], header=T)
            if(nrow(mut)==0){
                mut=NULL
            }
        } else if(is.null(mut.paths)){
            mut=NULL
        }
        if(!gene.specific.cn){
            gene.ref=NULL
        }
        cancan.res = cancan(seg, mut, hg, iterations=iterations, rho.vec=rho.vec, psi.vec=psi.vec, gene.ref=gene.ref, n.alternative.solutions=n.alt.solutions, chr.vec=chr.vec, error.weights=error.weights, automatic.error.weights=automatic.error.weights, continuous.segment=continuous.segment)
        output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_cancan.rds")
        saveRDS(cancan.res, output.path)
        output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_allele-specific_copy_number.tsv")
        write.table(cancan.res[["as.cn"]], output.path, sep="\t", row.names=F, col.names=T, quote=F)
        output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_purity.txt")
        write.table(round(cancan.res[["purity"]], 2), output.path, sep="\t", row.names=F, col.names=F, quote=F)
        output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_ploidy.txt")
        write.table(round(cancan.res[["ploidy"]], 2), output.path, sep="\t", row.names=F, col.names=F, quote=F)
        if("alternative.solutions" %in% names(cancan.res)){
            if(length(cancan.res[["alternative.solutions"]]) > 0){
                if(!dir.exists( paste0(output.dir, "/RESULTS/", tumor.ids[i], "/Alternative_solutions") )){
                    dir.create( paste0(output.dir, "/RESULTS/", tumor.ids[i], "/Alternative_solutions") )
                }
                for(j in 1:length(cancan.res[["alternative.solutions"]])){
                    if(!dir.exists( paste0(output.dir, "/RESULTS/", tumor.ids[i], "/Alternative_solutions/Alternative_solution_", j) )){
                        dir.create(paste0(output.dir, "/RESULTS/", tumor.ids[i], "/Alternative_solutions/Alternative_solution_", j))
                    }
                    output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/Alternative_solutions/Alternative_solution_", j, "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_allele-specific_copy_number.tsv")
                    write.table(cancan.res[["alternative.solutions"]][[j]][["as.cn"]], output.path, sep="\t", row.names=F, col.names=T, quote=F)
                    output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/Alternative_solutions/Alternative_solution_", j, "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_purity.txt")
                    write.table(round(cancan.res[["alternative.solutions"]][[j]][["purity"]], 2), output.path, sep="\t", row.names=F, col.names=F, quote=F)
                    output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/Alternative_solutions/Alternative_solution_", j, "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_ploidy.txt")
                    write.table(round(cancan.res[["alternative.solutions"]][[j]][["ploidy"]], 2), output.path, sep="\t", row.names=F, col.names=F, quote=F)
                }
            }
        }
    }
}

#
