#' plot_cancan function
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
#' plot_cancan(param1, param2)
#' @export

plot_cancan = function(cancan.res.paths, plot.dirs, tumor.ids, suffix=NULL, hg, seg.paths, n.alt.solutions=0, chr.vec=1:22){
    n.files = length(cancan.res.paths)
    print("Plotting CANCAN results")
    for(i in 1:n.files){
        print(paste("Sample", i, "of", length(tumor.ids), "-", tumor.ids[i]))
        cancan.res = readRDS(cancan.res.paths[i])
        if(is.null(cancan.res)){
            print("No valid CANCAN result")
            next
        }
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
                plot.path = paste0(plot.dir, "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_cancan_result.png")
            } else {
                plot.res = cancan.res[["alternative.solutions"]][[j-1]]
                plot.dir.alt.tmp = paste0(plot.dir.alt, "/Alternative_solution_", j-1)
                if(!dir.exists(plot.dir.alt.tmp)){
                    dir.create(plot.dir.alt.tmp)
                }
                plot.path = paste0(plot.dir.alt.tmp, "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_alternative_solution_", j-1, "_cancan_result.png")
            }
            plot_sunrise(plot.path, cancan.res=plot.res, tumor.ids[i], hg,  seg.path=seg.paths[i], chr.vec=chr.vec)		    
        }
    }
}

#
