#' plot_subclonality_track function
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
#' plot_subclonality_track(param1, param2)
#' @export

plot_subclonality_track = function(cancan.res, hg, min.pval=-20, thresh.pval=0.01){
    s = cancan.res[["seg.error"]]
    cumsum.glob.pos = hg$end.pos[which(hg$arm=='q')]
    max.x.axis = sum(cumsum.glob.pos)
    cumsum.glob.pos = cumsum(c(0, cumsum.glob.pos[-length(cumsum.glob.pos)]))
    names(cumsum.glob.pos) = hg$chr[which(hg$arm=='q')]
    s$glob.start = s$start.pos + cumsum.glob.pos[match(s$chr, 
        names(cumsum.glob.pos))]
    s$glob.end = s$end.pos + cumsum.glob.pos[match(s$chr, 
        names(cumsum.glob.pos))]
    arm.bound = convert_glob_seg(hg[hg$arm=="p", ], hg)$glob.end.pos
    pval.tab = s[, c("pval.mu0", "pval.mu1", "pval.mu")]
    pval.tab = log10(pval.tab)
    pval.tab[pval.tab < min.pval] = min.pval
    pval.tab = -pval.tab
    bonferroni.thresh = -log10(thresh.pval/length(which(!is.na(pval.tab))))
    # Plot continuous CN track
    plot(1,1,'n', xlim=c(0, max.x.axis), ylim=c(-0.02,3.02), xaxt='n', yaxt='n', xlab='', 
        ylab='', xaxs='i', yaxs='i', main='', bty="n")
    sf = 0.7 # scaling factor
    axis(side=2, at=1:3-0.5, labels=c("Minor\nCN", "Major\nCN", "Total\nCN "),col='white', 
        lwd=2, col.axis='grey60', cex.axis=4, font=2, line=7.5, las=0, adj=0)       
    axis(side=2, at=rep(1:3-0.5,each=5)+rep(c(-0.5, -0.25, 0, 0.25, 0.5)*sf, 3), 
        labels=NA,col=NA, col.ticks='grey80', las=1, lwd=5, lend=1, cex.axis=5)
    axis(side=2, at=rep(1:3-0.5,each=5)+rep(c(-0.50, -0.25, 0, 0.25, 0.50)*sf, 3), 
        labels=rep(c("-0.50", -0.25, 0, "+0.25", "+0.50"), 3),col=NA, col.ticks=NA, cex.axis=2, 
        las=1, col.axis='grey60', lend=1, line=-0.3)
    for(i in 1:3){ 
        rect(0, i-1 + (1-sf)/2, max.x.axis, i - (1-sf)/2, col="grey95", 
            border="grey60", lwd=7.5)
        select.sc = which(pval.tab[,i] > bonferroni.thresh)
        for(j in select.sc){
            rect(s$glob.start[j], i-1 + (1-sf)/2, s$glob.end[j], i - (1-sf)/2, col="#FFFEC4",   #col="#D5D548", 
                border="grey60", lwd=0)
        }
        abline(h=i-0.5, col="grey80", lwd=20)
        abline(h=i-0.5 + c(-0.25, 0.25)*sf, col="grey60", lty=3, lwd=5)
        est.cn = s[, c("mu0", "mu1", "mu")[i]]
        rel.cn = est.cn-round(est.cn)
        segments(s$glob.start, (rel.cn*sf)+i-0.5, s$glob.end, 
            col=c("#945119", "#216E6E", "black")[i], lwd=15, lend=1)    
        segments(x0=arm.bound, y0=i-1+(1-sf)/2, y1=i-(1-sf)/2,  col='grey90', lwd=2.5, lend=1)  
        if(length(cumsum.glob.pos) > 1){
            segments(x0=cumsum.glob.pos[-1], y0=i-1+(1-sf)/2, y1=i-(1-sf)/2,  col='grey80', lwd=10, lend=1) 
        }      
        rect(0, i-1 + (1-sf)/2, max.x.axis, i - (1-sf)/2, border="grey60", lwd=7.5)
    }
    # Plot pval track
    max.y = max(pval.tab, na.rm=T)
    plot(1,1,'n', xlim=c(0, max.x.axis), ylim=c(0,max.y*1.03), xaxt='n', yaxt='n', xlab='', 
        ylab='', xaxs='i', yaxs='i', main='', bty="n")
    axis(side=2, at=max.y/2, labels="P-value\n(-log10)", col=NA, cex.axis=4,  line=7.5, las=0, col.axis='grey60', font=2)
    axis(2, col.ticks="grey80", col=NA, col.axis="grey60", lwd.tick=5, cex.axis=2, las=1)
    rect(0, 0, max.x.axis, max.y*1.03, col="grey95", border="grey60", lwd=7.5)
    abline(h=bonferroni.thresh, lty=1, col="red", lwd=10)
    abline(v=arm.bound, col='grey90', lwd=2.5)
    if(length(cumsum.glob.pos) > 1){
        abline(v=cumsum.glob.pos[-1], col='grey80', lwd=10)
    }
    rect(0, 0, max.x.axis, max.y*1.03, border="grey60", lwd=15)
    for(i in 1:3){
        segments(s$glob.start, pval.tab[,i], s$glob.end, 
            col=c("#945119", "#216E6E", "black")[i], lwd=25, lend=1)
    }
}

