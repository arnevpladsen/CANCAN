#' plot_baf function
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
#' plot_baf(param1, param2)
#' @export

plot_baf = function(pcf.res, pcf.input, chrom, case.id, k, max.n.baf=10000){
	n.bafs = pmin(nrow(pcf.input), max.n.baf)
	pcf.input = pcf.input[1:n.bafs, ]
	pcf.res = pcf.res[pcf.res$a < pcf.input$pos[n.bafs], ]
	#	end.seg = match(pcf.res$b, pcf.input$pos)
	seg.break = (pcf.res$b + 0.5)[-length(pcf.res$b)]	
	par(mar=c(1,4,ifelse(k==1, 4, 1),2))
	if(k==1){
		main = paste(case.id, "  -  chrom", chrom)
	} else {
		main = ""
	}
	plot(pcf.input$baf, col='blue', pch=16, xlab='', 
		ylab='', ylim=c(0,1), xaxt='n', main=main)
	abline(h=0.5, col='grey70')
	abline(v=seg.break, col='red', lwd=1)
	legend("topleft", legend=k)
}

