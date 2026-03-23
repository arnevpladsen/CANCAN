#' subclonality_analysis function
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
#' subclonality_analysis(param1, param2)
#' @export

subclonality_analysis = function(cancan.res, plot.L.curve=F){
	seg.error = cancan.res[[length(cancan.res)]][["seg.error"]]
	n.cr = seg.error$n.cr
	l.error = seg.error[, c("mu.error.l.adj", "mu0.error.l.adj", "mu1.error.l.adj")]
	pval = seg.error[, c("pval.mu", "pval.mu0", "pval.mu1")]
    pval[pval==0] = NA
	cn.est = seg.error[, c("mu", "mu0", "mu1")]
	pval.thresh = 0.05 / nrow(seg.error)
	for(i in 1:3){
		tmp.l.error = l.error[,i]
		order.error = order(tmp.l.error, decreasing=T)
		order.error = order.error[!order.error %in% which(is.na(tmp.l.error))]
		tmp.l.error = tmp.l.error[order.error]
		tmp.n.cr = n.cr[order.error]
		n.seg = length(tmp.n.cr)
		x.coor = sapply(1:n.seg, function(x) 1 - sum(tmp.n.cr[x:n.seg])/sum(tmp.n.cr))
		y.coor = sapply(1:n.seg, function(x) sum(tmp.l.error[x:n.seg] * tmp.n.cr[x:n.seg])/
			sum(tmp.n.cr[x:n.seg]) )
		y.coor = y.coor/max(y.coor, na.rm=T)		
			
		# Plot vulcano plots
		par(mar=c(5,5,4,1))
		tmp.pval = pval[order.error, i]
		cn.diff = cn.est[order.error, i]-round(cn.est[order.error, i])
		minus = which(cn.diff < 0)
		plus = which(cn.diff >= 0)
		x.range = c(-max(tmp.l.error, na.rm=T), max(tmp.l.error, na.rm=T)) * 1.01
		x.coor.v = c(-tmp.l.error[minus], tmp.l.error[plus]) 
		y.coor.v = -log10(c(tmp.pval[minus], tmp.pval[plus])) 
		y.range = c(0, -log10(min(pval, na.rm=T))) * 1.01
		plot(1, 1,  type="n", xlim=x.range, ylim=y.range, yaxs="i", xaxs="i",
			ylab="", xlab="Error", xaxt="n", main=c("Total CN", "Minor CN", "Major CN")[i])	
			abline(h=-log10(pval.thresh), col="#E9E527", lwd=2)
			abline(v=0)
			points(x.coor.v, y.coor.v, pch=16, col="#375C8C", cex=2)
			max.x.axis = floor(max(x.range))
			axis(side=1, at=c(-max.x.axis, -max.x.axis/2, 0, max.x.axis/2, max.x.axis), 
				labels=c(max.x.axis, max.x.axis/2, 0, max.x.axis/2, max.x.axis))	
			title(ylab=c("p-value (-log10)", "", "")[i], line=2.1, cex.lab=1, font.lab=2)	
	
		# Plot line plots	
		if(plot.L.curve){
			candidate.cutoffs = which(tmp.pval < pval.thresh)
			fit.vec = rep(NA, length(candidate.cutoffs))
			if(length(fit.vec) == 0){
				subclonal = 0
			} else {
				for(j in 1:length(candidate.cutoffs)){
					a = candidate.cutoffs[j]
					correct.call.left = length(which(tmp.pval[1:a] < pval.thresh)) / 
						(length(which(tmp.pval[1:a] < pval.thresh)) + length(which(tmp.pval[1:a] >=pval.thresh)))
					correct.call.right = length(which(tmp.pval[(a+1):(length(tmp.pval))] > pval.thresh)) / 
						(length(which(tmp.pval[(a+1):(length(tmp.pval))] > pval.thresh)) + length(which(tmp.pval[(a+1):(length(tmp.pval))] < pval.thresh)))
					fit.vec[j] = correct.call.left + correct.call.right
				}
				subclonal = candidate.cutoffs[which(fit.vec == max(fit.vec, na.rm=T))[1]]
			}
			par(mar=c(4,8,0,4))
			plot(x.coor, y.coor, xlim=c(0,1), ylim=c(0,1), type="l", col="#BD2E27", lwd=2, 
				xlab="Fraction genome", ylab="Scaled total error", yaxt="n")
			abline(v=x.coor[subclonal], col="#E9E527", lwd=3)
			axis(2, c(0,0.5,1))
						
		}
	}		
	
}

