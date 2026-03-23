#' plot_subclonal_track function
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
#' plot_subclonal_track(param1, param2)
#' @export

plot_subclonal_track = function(cancan.res, hg, pval.thresh=0.05){
    par(mar=c(1,5,0,1)) 
    s = cancan.res[[length(cancan.res)]][["seg.error"]]
    cumsum.glob.pos = hg$end.pos[which(hg$arm=='q')]
    max.x.axis = sum(cumsum.glob.pos)
    cumsum.glob.pos = cumsum(c(0, cumsum.glob.pos[-length(cumsum.glob.pos)]))
    names(cumsum.glob.pos) = hg$chr[which(hg$arm=='q')]
    s$glob.start = s$start.pos + cumsum.glob.pos[match(s$chr, 
        names(cumsum.glob.pos))]
    s$glob.end = s$end.pos + cumsum.glob.pos[match(s$chr, 
        names(cumsum.glob.pos))]
    pval.thresh = pval.thresh/nrow(s)
    pval = s[, c("pval.mu0", "pval.mu1", "pval.mu")]	
    plot(1,1,'n', xlim=c(0, max.x.axis), ylim=c(-0.1,3.1), xaxt='n', yaxt='n', xlab='', 
        ylab='', xaxs='i', yaxs='i', main='', bty="n", bg="grey80")
    rect(0, -0.1, max.x.axis, 3.1, col="grey98")
    abline(h=c(0.5, 1.5, 2.5), col="grey92", lwd=3)
    for(i in 1:3){
        select.subclonal = which(pval[,i] < pval.thresh)
        for(j in select.subclonal){
            rect(s$glob.start[j], i-0.9, s$glob.end[j], i-0.1, col="#D5D548", 
                border=NA)
        }
    
    }	
    rect(0, -0.1, max.x.axis, 3.1, col=NA)
    axis(side=2, at=c(0.5, 1.5, 2.5), labels=c("Minor CN", "Major CN", "Total CN "), 
        las=1, tick=NA, col=NA, col.axis='grey60', cex.axis=0.8, font=2, line=1)
}

