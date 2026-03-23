#' plot_pval_track function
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
#' plot_pval_track(param1, param2)
#' @export

plot_pval_track = function(cancan.res, hg, min.pval=-20, thresh.pval=0.01){
    par(mar=c(1,5,0,1)) 
    s = cancan.res[[length(cancan.res)]][["seg.error"]]
    cumsum.glob.pos = hg$end.pos[which(hg$arm=='q')]
    max.x = sum(cumsum.glob.pos)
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
    max.y = max(pval.tab, na.rm=T)
    bonferroni.thresh = -log10(thresh.pval/length(which(!is.na(pval.tab))))

    plot(1,1,'n', xlim=c(0, max.x), ylim=c(0,max.y*1.03), xaxt='n', yaxt='n', xlab='', 
        ylab='', xaxs='i', yaxs='i', main='', bty="n")
    axis(side=2, at=max.y/2, labels="p-value\n(-log10)", col=NA, cex.axis=0.8, lwd=2, line=1.3, las=1, col.axis='grey60', font=2)
    axis(2, col.ticks="grey80", col=NA, col.axis="grey60")
    rect(0, 0, max.x, max.y*1.03, col="grey95", border="grey60", lwd=3)
    for(i in 1:3){
        segments(s$glob.start, pval.tab[,i], s$glob.end, 
            col=c("#238C79", "#0F5959", "black")[i], lwd=5, lend=1)
    }
    abline(h=bonferroni.thresh, lty=1, col="red")
    abline(v=arm.bound, col='grey90', lwd=0.5)
    abline(v=cumsum.glob.pos[-1], col='grey80', lwd=2)
}

