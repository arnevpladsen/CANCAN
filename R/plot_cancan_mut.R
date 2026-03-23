#' plot_cancan_mut function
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
#' plot_cancan_mut(param1, param2)
#' @export

plot_cancan_mut = function(cancan.res.paths, seg.paths, plot.dir, tumor.ids, hg){
	n.files = length(cancan.res.paths)
	print("Plotting somatic mutation details:")
	for(i in 1:n.files){	
		case.id = tumor.ids[i]
		print(paste(i, case.id))
		cancan.res = readRDS(cancan.res.paths[i])
		if(is.null(cancan.res)){
			print("Missing CANCAN results")
			next
		}
		if(is.null(cancan.res[[length(cancan.res)]][["mutation.cn"]])){
			print("Missing mutation data")
			next
		}
        seg.list = readRDS(seg.paths[i])
		cr = seg.list[["cr"]]
		baf = seg.list[["baf"]]
		plot.path = paste0(plot.dir, case.id, "_focal_mutation_analysis.pdf")
		pdf(plot.path, width=8, height=5)
		plot_chr_seg_mut(cancan.res, hg, cr, baf, case.id, min.frag.length=0, 
			plot.n.total=10, focal.interval=3*10^7)
		dev.off()
	}
}

