#' plot_line_seg function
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
#' plot_line_seg(param1, param2)
#' @export

plot_line_seg = function(cancan.res, hg, min.frag.length=0, plot.n.minor=4, plot.n.major=6, plot.n.total=10){
    # Plot total copy number track	
    as.cn = cancan.res[[length(cancan.res)]][["as.cn"]]
    s = continuous_segments(as.cn, hg)
    cumsum.glob.pos = hg$end.pos[which(hg$arm=='q')]
    max.x.axis = sum(cumsum.glob.pos)
    cumsum.glob.pos = cumsum(c(0, cumsum.glob.pos[-length(cumsum.glob.pos)]))
    names(cumsum.glob.pos) = hg$chr[which(hg$arm=='q')]
    s$glob.start = s$start.pos + cumsum.glob.pos[match(s$chr, 
        names(cumsum.glob.pos))]
    s$glob.end = s$end.pos + cumsum.glob.pos[match(s$chr, 
        names(cumsum.glob.pos))]
    arm.bound = convert_glob_seg(hg[hg$arm=="p", ], hg)$glob.end.pos
    xlim = c(0, max.x.axis)
    max.y = ifelse(max(s$total.cn)>100, 100, max(s$total.cn))
    min.y = pmax(min(s$total.cn, na.rm=T)-1, 0)
    ylim = c(min.y-0.1, max.y*1.4)
    cex.main = 2
    lwd.seg = 3
    lwd.vert = 0.5
    par(mar=c(1,5,0,1)) 
    plot(1,1,'n', xlim=xlim, ylim=log2(ylim+1), xaxt='n', yaxt='n', xlab='', 
        ylab='', xaxs='i', yaxs='i', main='', bty="n")
    rect(xlim[1], log2(ylim+1)[1], xlim[2], log2(ylim+1)[2])
    y.grid = c(0,1,2,3,4,6,10,20,40,80)
    abline(v=arm.bound, col='grey90', lwd=0.5)
    abline(v=cumsum.glob.pos[-1], col='grey80', lwd=2)
    abline(h=log2(y.grid +1), col='grey90', lty=2, lwd=2 )
    axis(2, at=log2(y.grid +1), labels= y.grid, col=NA, col.tick='grey80', 
        col.axis='grey60', cex.axis=1, las=1)
    axis(2, at=mean(log2(ylim+1)), labels="Copy number", col.axis="grey60", tick=F, line=2.5, font=2)
    text( x=(cumsum.glob.pos + c(cumsum.glob.pos[-1], max.x.axis))/2, 
        y=log2(max(ylim)*0.95+1), labels=names(cumsum.glob.pos), col='grey60', 
        pos=1, cex=1)
    segments(x0=s$glob.start-(lwd.vert*1.1*10^6),
        x1=s$glob.end+(lwd.vert*1.1*10^6),y0=log2(s$total.cn+1), 
        lwd=lwd.seg, col='black', lend=1) #'#DA4227'
    x.vec = rep(NA, nrow(s)*2)
    x.vec[seq(1,length(x.vec), 2)] = s$glob.start
    x.vec[seq(2,length(x.vec), 2)] = s$glob.end
    y.vec = rep(log2(s$total.cn+1), each=2)
    lines(x.vec, y.vec, lwd=lwd.vert)
}

