#' plot_baf_segmentation function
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
#' plot_baf_segmentation(param1, param2)
#' @export

plot_baf_segmentation = function(cr, baf, comb.seg, file.name){
	comb.seg = comb.seg[!is.na(comb.seg$mean.baf), ]
	pdf(file.name)
	par(mfrow=c(4,4), mar=c(1,1,1,1))
	for(j in 1:nrow(comb.seg)){
		select.b = which(baf$chr == comb.seg$chr[j] & baf$pos >= comb.seg$start.pos[j] & 
				baf$pos <= comb.seg$end.pos[j])
		b = baf$baf[select.b]
		dens = density(b)
		plot(dens, xlim=c(0,1), main=paste("chr", comb.seg$chr[j]), ylab="", xlab="", xaxt="n", yaxt="n")
		abline(v=0.5)
		abline(v=comb.seg$mean.baf[j], col="blue")
		abline(v=1-comb.seg$mean.baf[j], col="blue")			
		se.baf = c(comb.seg$mean.baf[j]-comb.seg$se.baf[j], comb.seg$mean.baf[j]+comb.seg$se.baf[j])
		abline(v=se.baf, lty=2, col="blue", lwd=0.5)
		abline(v=1-se.baf, lty=2, col="blue", lwd=0.5)
		text(0.8, max(dens$y)*0.8, paste("n:", length(b)))	
	}
	dev.off()
}

