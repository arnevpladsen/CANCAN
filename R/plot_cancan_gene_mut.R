#' plot_cancan_gene_mut function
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
#' plot_cancan_gene_mut(param1, param2)
#' @export

plot_cancan_gene_mut = function(cancan.res.paths, seg.paths, plot.dirs, tumor.ids, hg, gene.ref, gene.vec=NULL, n.alt.solutions=0, focal.interval=5*10^5){
    n.files = length(cancan.res.paths)
    print("Plotting mutation and gene-specific copy number details:")
    for(i in 1:n.files){	
        print(paste(i, tumor.ids[i]))
        cancan.res = readRDS(cancan.res.paths[i])
        if(is.null(cancan.res)){
            print("Missing CANCAN results")
            next
        }
        if(is.null(cancan.res[["mutation.cn"]]) & is.null(gene.vec)){
            print("Missing mutation data")
            next
        }
        seg = readRDS(seg.paths[i])
        plot.dir = plot.dirs[i]
        if(n.alt.solutions > 0){
            n.alt.solutions = pmin(2, length(cancan.res[["alternative.solutions"]]))
            plot.dir.alt = paste0(plot.dir, "/Alternative_solutions")
            if(!dir.exists(plot.dir.alt)){
                dir.create(plot.dir.alt)
            }
        }
        for(j in 1:(1+n.alt.solutions)){
            if(j==1){
                plot.res = cancan.res
                plot.path = paste0(plot.dir, "/", tumor.ids[i], "_cancan_mutation_gene_cn.pdf")
            } else {
                plot.res = cancan.res[["alternative.solutions"]][[j-1]]
                plot.dir.alt.tmp = paste0(plot.dir.alt, "/Alternative_solution_", j-1)
                if(!dir.exists(plot.dir.alt.tmp)){
                    dir.create(plot.dir.alt.tmp)
                }
                plot.path = paste0(plot.dir.alt.tmp, "/", tumor.ids[i], "_alternative_solution_", j-1, "_cancan_mutation_gene_cn.pdf")
            }
            plot_gene_mut(cancan.res=plot.res, gene.vec=gene.vec, seg=seg, hg=hg, gene.ref=gene.ref, plot.path=plot.path, case.id=tumor.ids[i], focal.interval=focal.interval)
        }
    }
}

