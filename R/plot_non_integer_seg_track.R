#' plot_non_integer_seg_track function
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
#' plot_non_integer_seg_track(param1, param2)
#' @export

plot_non_integer_seg_track = function(cancan.res, hg){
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
    arm.bound = convert_glob_seg(hg[hg$arm=="p", ], hg)$glob.end.pos
    plot(1,1,'n', xlim=c(0, max.x.axis), ylim=c(-0.02,3.02), xaxt='n', yaxt='n', xlab='', 
        ylab='', xaxs='i', yaxs='i', main='', bty="n")
    sf = 0.8 # scaling factor
    axis(side=2, at=1:3-0.5, labels=c("Minor CN", "Major CN", "Total CN "),col='white', 
        lwd=2, col.axis='grey60', cex.axis=0.8, font=2, line=1, las=1, adj=0)		
    axis(side=2, at=rep(1:3-0.5,each=5)+rep(c(-0.5, -0.25, 0, 0.25, 0.5)*sf, 3), 
        labels=NA,col=NA, col.ticks='grey80', las=1, lwd=1, lend=1)
    axis(side=2, at=rep(1:3-0.5,each=5)+rep(c(-0.50, -0.25, 0, 0.25, 0.50)*sf, 3), 
        labels=rep(c("-0.50", -0.25, 0, "+0.25", "+0.50"), 3),col=NA, col.ticks=NA, cex.axis=0.4, 
        las=1, col.axis='grey60', lend=1, line=-0.3)
    for(i in 1:3){
        rect(0, i-1 + (1-sf)/2, max.x.axis, i - (1-sf)/2, col="grey95", 
            border="grey60", lwd=1.5)
        abline(h=i-0.5, col="grey80", lwd=4)
        abline(h=i-0.5 + c(-0.25, 0.25)*sf, col="grey60", lty=3)
        est.cn = s[, c("mu0", "mu1", "mu")[i]]
        rel.cn = est.cn-round(est.cn)
        segments(s$glob.start, (rel.cn*sf)+i-0.5, s$glob.end, 
            col=c("#238C79", "#0F5959", "black")[i], lwd=5, lend=1)	
        segments(x0=arm.bound, y0=i-1+(1-sf)/2, y1=i-(1-sf)/2,  col='grey90', lwd=0.5, lend=1)	
        segments(x0=cumsum.glob.pos[-1], y0=i-1+(1-sf)/2, y1=i-(1-sf)/2,  col='grey80', lwd=2, lend=1)	
    }
}

